"""Command line: python -m portfem {tune,length,validate} ... (sizes in mm, volume in litres)."""
import argparse, json, sys, time, warnings
from . import Port, Box, tune, length_for, validate

def main(argv=None):
    ap = argparse.ArgumentParser(prog='portfem', description='Finite-element tuning of a round loudspeaker port (flares and end corrections included).')
    sub = ap.add_subparsers(dest='cmd', required=True)
    def geo(p):
        p.add_argument('-d', '--diameter', type=float, required=True, help='bore diameter, mm')
        p.add_argument('-V', '--volume', type=float, required=True, help='net box volume, litres (box minus port, bracing, driver)')
        p.add_argument('--flare', type=float, default=0.0, help='round-over radius at both ends, mm (default 0 = sharp)')
        p.add_argument('--flare-out', type=float, help='round-over radius at the outside mouth, mm')
        p.add_argument('--flare-in', type=float, help='round-over radius at the mouth inside the box, mm')
        p.add_argument('--wall', type=float, default=2.0, help='port tube wall, mm (default 2)')
        p.add_argument('--panel', type=float, default=3.0, help='thickness of the panel the port exits through, mm (default 3)')
        p.add_argument('--baffle', type=float, help='diameter of the flat face around the outer mouth, mm (default: the box itself)')
        p.add_argument('--clearance', type=float, help='inner mouth to the far wall, mm (default max(60, diameter))')
        p.add_argument('--check', action='store_true', help='repeat on a 2x finer mesh and a bigger sphere, report the change')
        p.add_argument('--json', action='store_true', help='print JSON')
    t = sub.add_parser('tune', help='fb of a given port'); geo(t)
    t.add_argument('-L', '--length', type=float, required=True, help='port length lip to lip, flares included, mm')
    l = sub.add_parser('length', help='port length for a target fb'); geo(l)
    l.add_argument('--fb', type=float, required=True, help='target tuning, Hz')
    l.add_argument('-L', '--length', type=float, help='first guess, mm (default: lumped estimate)')
    v = sub.add_parser('validate', help='check the solver against exact tube resonances')
    v.add_argument('--quick', action='store_true', help='only the two tubes, no convergence study')
    a = ap.parse_args(argv)
    warnings.filterwarnings('ignore')
    t0 = time.time()
    if a.cmd == 'validate':
        res = validate(quick=a.quick)
    else:
        bx = Box(a.volume, a.panel, a.baffle, a.clearance)
        if a.cmd == 'tune':
            res = tune(Port(a.diameter, a.length, a.flare, a.flare_out, a.flare_in, a.wall), bx, check=a.check)
        else:
            import numpy as np
            from .fem import C
            r = a.diameter/2000; guess = a.length or 1000*(np.pi*r**2*C**2/(a.volume*1e-3*(2*np.pi*a.fb)**2)-1.5*r)
            p = Port(a.diameter, max(guess, (a.flare_out if a.flare_out is not None else a.flare)+(a.flare_in if a.flare_in is not None else a.flare)+1),
                     a.flare, a.flare_out, a.flare_in, a.wall)
            res = length_for(a.fb, p, bx, check=a.check)
    res['seconds'] = round(time.time()-t0, 1)
    if getattr(a, 'json', False): print(json.dumps(res, indent=1)); return
    if a.cmd == 'validate':
        for r in res['rows']: print(f"{r['case']:28s} FEM {r['f_fem_hz']:.3f} Hz  exact {r['f_exact_hz']:.3f} Hz  error {r['err_pct']:+.3f} %")
        for r in res.get('convergence', []): print(f"  {r['case']:26s} {r['change']:14s} moves it {r['vs_base_pct']:+.4f} %")
        if 'unflanged_zero_wall' in res: print(f"  unflanged, wall extrapolated to 0: error {res['unflanged_zero_wall']['err_pct']:+.3f} %")
    else:
        print(f"fb {res['fb_hz']:.2f} Hz   port {res['length_mm']:.1f} mm lip to lip")
        print(f"equivalent length {res['equivalent_length_mm']:.1f} mm: end correction {res['end_correction_mm']:.1f} mm = {res['end_correction_per_radius']:.3f} x radius")
        if 'check_change_pct' in res: print(f"finer mesh + bigger sphere moves fb {res['check_change_pct']:+.4f} %")
    print(f"({res['seconds']} s)")

if __name__ == '__main__': main()
