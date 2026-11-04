"""Checks against exact results: a closed tube with an open end resonates at c / 4(L + d), with the
end correction d = 0.8216 a in an infinite flange and 0.6133 a for a thin unflanged wall
(Levine & Schwinger 1948). Mesh-size and sphere-size changes must not move the answers."""
import numpy as np
from shapely.geometry import box
from .fem import Model, mesh_of, size_field, circle, HALF, C

def tube_case(flanged, a=0.0175, L=0.300, wall=0.0005, R=0.25, h=0.004):
    """Quarter-wave tube driven by a piston at its closed end; returns FEM vs exact (SI units)."""
    if flanged:                                    # tube flush in an infinite wall (x = 0), half-space outside
        fluid = box(-L, 0, 0, a).union(circle(0, R).intersection(box(0, 0, R, R)))
        cen = 0.0; fine = box(-L, 0, .02, a+.02)
    else:                                          # thin-walled tube in free space, closed by a cap
        cen = -L/2; Rs = L/2+R-0.15
        solid = box(-L-wall, 0, 0, a+wall).difference(box(-L, 0, 1, a))
        fluid = circle(cen, Rs).intersection(HALF).difference(solid); R = Rs
        fine = box(-L-.02, 0, .02, a+.02)
    m = mesh_of(fluid, size_field(h, None, 0.04, fine, None, fluid))
    mod = Model(m, lambda x: (np.abs(x[0]+L) < 1e-9) & (x[1] < a+1e-9), cen, R)
    d = (0.8216 if flanged else 0.6133)*a
    f_exact = C/(4*(L+d))
    f = mod.peak(0.9*f_exact, 1.1*f_exact)
    return dict(case='flanged' if flanged else f'unflanged (wall {wall*1000:g} mm)', f_fem_hz=round(f, 3),
                f_exact_hz=round(f_exact, 3), err_pct=round(100*(f/f_exact-1), 3), dofs=int(mod.ndof))

def validate(quick=False):
    """Both tubes, plus (unless quick) mesh / sphere convergence and the zero-wall limit."""
    rows = [tube_case(True), tube_case(False)]
    out = dict(rows=rows)
    if quick: return out
    conv = []
    for fl, row in zip((True, False), rows):
        for change, kw in (('mesh 2x finer', dict(h=0.002)), ('sphere 0.40 m', dict(R=0.40)), ('sphere 0.20 m', dict(R=0.20))):
            r = tube_case(fl, **kw)
            conv.append(dict(case=row['case'], change=change, f_fem_hz=r['f_fem_hz'], vs_base_pct=round(100*(r['f_fem_hz']/row['f_fem_hz']-1), 4)))
    # the unflanged exact value is for a zero-thickness wall: halve the wall and extrapolate (error ~ linear in it)
    thin = [tube_case(False, wall=w, h=0.002)['f_fem_hz'] for w in (0.0005, 0.00025)]
    f0 = 2*thin[1]-thin[0]
    out.update(convergence=conv, unflanged_zero_wall=dict(f_fem_hz=round(f0, 3), err_pct=round(100*(f0/rows[1]['f_exact_hz']-1), 3)))
    return out
