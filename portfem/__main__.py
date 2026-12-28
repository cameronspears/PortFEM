"""Command line: python -m portfem {tune,length,fit,validate} ... (sizes in mm, volume in liters)."""
import argparse, json, math, time, warnings
from . import Port, Box, Cabinet, C, tune, length_for, validate

def main(argv=None):
    ap = argparse.ArgumentParser(prog='portfem', description='Finite-element tuning of a round loudspeaker port (flares and end corrections included).')
    sub = ap.add_subparsers(dest='cmd', required=True)
    def geo(p, fixed=False):
        p.add_argument('-d', '--diameter', type=float, required=True, help='bore diameter, mm')
        if fixed:
            p.add_argument('--before-port', type=float, required=True, help='liters left after the driver and braces, before adding the port')
            p.add_argument('--depth', type=float, required=True, help='inside depth from panel to opposite wall, mm')
            p.add_argument('--min-gap', type=float, required=True, help='space to leave between inner lip and opposite wall, mm')
        else:
            p.add_argument('-V', '--volume', type=float, required=True, help='net box volume, liters (box minus port, bracing, driver)')
            p.add_argument('--clearance', type=float, help='inner mouth to the far wall, mm (default max(60, diameter))')
        p.add_argument('--flare', type=float, default=0.0, help='round-over radius at both ends, mm (default 0 = sharp)')
        p.add_argument('--flare-out', type=float, help='round-over radius at the outside mouth, mm')
        p.add_argument('--flare-in', type=float, help='round-over radius at the mouth inside the box, mm')
        p.add_argument('--wall', type=float, default=2.0, help='port tube wall, mm (default 2)')
        p.add_argument('--panel', type=float, default=3.0, help='thickness of the panel the port exits through, mm (default 3)')
        p.add_argument('--baffle', type=float, help='diameter of the flat face around the outer mouth, mm (default: the box itself)')
        p.add_argument('--check', action='store_true', help='repeat on a 2x finer mesh and a bigger sphere, report the change')
        p.add_argument('--json', action='store_true', help='print JSON')
    t = sub.add_parser('tune', help='fb of a given port'); geo(t)
    t.add_argument('-L', '--length', type=float, required=True, help='port length lip to lip, flares included, mm')
    for cmd, help_text in [('length', 'port length for a known net volume'), ('fit', 'fit a port in an existing cabinet')]:
        l = sub.add_parser(cmd, help=help_text); geo(l, fixed=cmd == 'fit')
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
        if a.cmd == 'fit':
            bx = Cabinet(a.before_port, a.depth, a.min_gap, a.panel, a.baffle)
            volume = a.before_port
        else:
            bx = Box(a.volume, a.panel, a.baffle, a.clearance)
            volume = a.volume
        p = Port(a.diameter, a.length, a.flare, a.flare_out, a.flare_in, a.wall)
        try:
            if a.cmd == 'tune':
                res = tune(p, bx, check=a.check)
            else:
                if not all(math.isfinite(x) and x > 0 for x in (volume, a.fb, a.diameter)):
                    ap.error('use a positive volume, target frequency and bore diameter')
                r = a.diameter/2000
                guess = a.length or 1000*(math.pi*r**2*C**2/(volume*1e-3*(2*math.pi*a.fb)**2)-1.5*r)
                p.length_mm = max(guess, sum(p.flares())+1)
                res = length_for(a.fb, p, bx, check=a.check)
        except (ValueError, RuntimeError) as exc:
            ap.error(str(exc))
    res['seconds'] = round(time.time()-t0, 1)
    if getattr(a, 'json', False): print(json.dumps(res, indent=1)); return
    if a.cmd == 'validate':
        for r in res['rows']: print(f"{r['case']:28s} FEM {r['f_fem_hz']:.3f} Hz  exact {r['f_exact_hz']:.3f} Hz  error {r['err_pct']:+.3f} %")
        for r in res.get('convergence', []): print(f"  {r['case']:26s} {r['change']:14s} moves it {r['vs_base_pct']:+.4f} %")
        if 'unflanged_zero_wall' in res: print(f"  unflanged, wall extrapolated to 0: error {res['unflanged_zero_wall']['err_pct']:+.3f} %")
    else:
        print(f"fb {res['fb_hz']:.2f} Hz   port {res['length_mm']:.1f} mm lip to lip")
        if a.cmd == 'fit':
            print(f"Gap to back wall {res['gap_mm']:.1f} mm. Port takes {res['port_volume_l']:.3f} L, leaving {res['net_volume_l']:.3f} L.")
        print(f"equivalent length {res['equivalent_length_mm']:.1f} mm: end correction {res['end_correction_mm']:.1f} mm = {res['end_correction_per_radius']:.3f} x radius")
        if 'check_change_pct' in res: print(f"finer mesh + bigger sphere moves fb {res['check_change_pct']:+.4f} %")
    print(f"({res['seconds']} s)")

if __name__ == '__main__': main()
