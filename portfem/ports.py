"""Ported boxes: a round port (straight or with round-over flares) on the axis of a box.

fb here is the frequency where the air load on the driver (box + port, seen from the driver) peaks.
That is the driver's excursion minimum: the dip between the two impedance peaks that you measure.
"""
from dataclasses import dataclass
from typing import Optional
import numpy as np
import shapely
from shapely.geometry import Polygon, box
from .fem import Model, mesh_of, size_field, circle, HALF, C

@dataclass
class Port:
    """A round port. All sizes in mm. length_mm runs lip to lip, flares included. A flare is a
    quarter-round round-over of that radius, tangent to the bore, ending on a flat face (0 = sharp edge)."""
    diameter_mm: float
    length_mm: float
    flare_mm: float = 0.0                   # both ends, unless flare_out_mm / flare_in_mm are given
    flare_out_mm: Optional[float] = None    # the outside mouth
    flare_in_mm: Optional[float] = None     # the mouth inside the box
    wall_mm: float = 2.0                    # tube wall thickness
    def flares(self):
        f = lambda v: self.flare_mm if v is None else v
        return f(self.flare_out_mm), f(self.flare_in_mm)

@dataclass
class Box:
    """The box, modelled as a cylinder of the same net air volume, coaxial with the port. Its shape
    hardly matters below its first internal mode (well above fb for any normal box)."""
    volume_l: float                          # net air volume: inside volume minus the port, bracing, driver
    panel_mm: float = 3.0                    # thickness of the panel the port exits through (outer lip flush with it)
    baffle_mm: Optional[float] = None        # diameter of the flat face around the outer mouth (default: the box's)
    clearance_mm: Optional[float] = None     # inner mouth to the far wall (default: max(60 mm, port diameter))

def profile(port):
    """(x, r) of the bore in metres, from the outer lip (x = 0) to the inner lip (x = L)."""
    a, L = port.diameter_mm/2000, port.length_mm/1000
    Ro, Ri = (v/1000 for v in port.flares())
    if Ro+Ri > L: raise ValueError('the two flares are longer than the port')
    t = np.radians(np.linspace(90.0, 0.0, 40))
    flare = lambda R: np.c_[R*(1-np.sin(t)), a+R*(1-np.cos(t))] if R > 0 else np.array([[0.0, a]])
    fo, fi = flare(Ro), flare(Ri)
    return np.r_[fo, np.c_[L-fi[::-1, 0], fi[::-1, 1]]]

def geometry(port, bx, extra_r=0.0):
    """The air (shapely polygon) of box + port + room, and where the piston and the sphere are
    (extra_r: metres added to the sphere, for convergence checks)."""
    prof = profile(port); L = prof[-1, 0]; a = port.diameter_mm/2000
    T, w = bx.panel_mm/1000, port.wall_mm/1000
    clear = (bx.clearance_mm if bx.clearance_mm is not None else max(60.0, port.diameter_mm))/1000
    bore = Polygon(np.r_[[[prof[0, 0], 0]], prof, [[prof[-1, 0], 0]]])
    shell = bore.buffer(w, join_style='mitre').difference(bore).intersection(box(0, 0, L, 1))
    x_p = L+clear                                         # the driver (piston) wall
    rev = lambda g: 2*np.pi*g.area*g.centroid.y           # Pappus: volume of revolution about the axis
    port_vol = rev(shell.union(bore).intersection(box(T, 0, x_p, 1)))
    Rb = np.sqrt((bx.volume_l*1e-3+port_vol)/(np.pi*(x_p-T)))
    if Rb < prof[:, 1].max()+w+0.005:
        raise ValueError(f'box too slim for the port: a {bx.volume_l} L cylinder this long is only {2000*Rb:.0f} mm across; '
                         'give a smaller clearance_mm or check the volume')
    inside = box(T, 0, x_p, Rb)
    Rf = max(Rb+T, (bx.baffle_mm or 0)/2000)
    solid = box(0, 0, x_p+T, Rb+T).difference(inside).union(box(0, 0, T, Rf)).union(shell)
    xc = (x_p+T)/2
    x0, _, x1, y1 = solid.bounds
    R = np.hypot(max(xc-x0, x1-xc), y1)+0.05+extra_r       # sphere around box and baffle, 50 mm clear
    fluid = circle(xc, R).intersection(HALF).difference(solid).union(bore.intersection(box(-1, 0, T, 1)))
    fluid = shapely.make_valid(fluid)
    if fluid.geom_type != 'Polygon': fluid = max(fluid.geoms, key=lambda g: g.area)
    vnet = rev(inside.difference(shell.union(bore)))
    pad = 2*port.wall_mm/1000+0.01
    return dict(fluid=fluid, inside=inside, port_zone=box(-0.01, 0, L+0.02, prof[:, 1].max()+pad),
                piston_x=x_p, Rb=Rb, xc=xc, R=R, vnet_m3=vnet, L=L, a=a)

def _model(g, h, h0):
    h_box = min(0.02, max(2*h, g['Rb']/12))                # pressure is nearly uniform in the box at fb
    m = mesh_of(g['fluid'], size_field(h, h_box*h/h0, 0.05, g['port_zone'], g['inside'], g['fluid']))
    pist = lambda x: (np.abs(x[0]-g['piston_x']) < 1e-9) & (x[1] < g['Rb']+1e-9)
    return Model(m, pist, g['xc'], g['R'])

def tune(port, bx, check=False, h_mm=None):
    """Simulate fb. Returns a dict: fb_hz, the port's equivalent length and end correction (what to
    use in a lumped box calculator for the same bore and net volume), and mesh size / DOF count.
    check=True repeats with a 2x finer mesh and a sphere 100 mm bigger and reports the change."""
    g = geometry(port, bx)
    a, V, S = g['a'], g['vnet_m3'], np.pi*g['a']**2
    h = (h_mm/1000) if h_mm else min(0.004, a/4.4)
    f0 = C/(2*np.pi)*np.sqrt(S/(V*(g['L']+1.5*a)))         # lumped first guess, for the search band only
    def fb_of(mod):
        for lo, hi in ((0.6, 1.6), (0.3, 3.0)):
            try: return mod.peak(lo*f0, hi*f0)
            except ValueError: pass
        raise RuntimeError('no fb found between 0.3x and 3x the lumped estimate')
    mod = _model(g, h, h); fb = fb_of(mod)
    Leff = S*C**2/(V*(2*np.pi*fb)**2)
    rd = lambda v, n: round(float(v), n)
    out = dict(fb_hz=rd(fb, 3), equivalent_length_mm=rd(Leff*1000, 2), length_mm=rd(g['L']*1000, 2),
               end_correction_mm=rd((Leff-g['L'])*1000, 2), end_correction_per_radius=rd((Leff-g['L'])/a, 4),
               net_volume_l=rd(V*1000, 4), box_diameter_mm=rd(2000*g['Rb'], 1), mesh_mm=rd(h*1000, 2), dofs=int(mod.ndof))
    if check:
        fb2 = fb_of(_model(geometry(port, bx, 0.1), h/2, h))
        out.update(fb_check_hz=rd(fb2, 3), check_change_pct=rd(100*(fb2/fb-1), 4))
    return out

def length_for(fb_hz, port, bx, tol_hz=0.005, **kw):
    """Port length (lip to lip, mm) that tunes the box to fb_hz; port.length_mm is the first guess.
    Uses fb ~ 1/sqrt(equivalent length): the end correction barely changes with length."""
    from dataclasses import replace
    a = port.diameter_mm/2000; S = np.pi*a**2
    p = port; hist = []
    for _ in range(8):
        r = tune(p, bx, **kw); hist.append((p.length_mm, r['fb_hz']))
        if abs(r['fb_hz']-fb_hz) < tol_hz: return dict(r, iterations=len(hist))
        Leff_target = S*C**2/(r['net_volume_l']*1e-3*(2*np.pi*fb_hz)**2)
        p = replace(p, length_mm=p.length_mm+(Leff_target*1000-r['equivalent_length_mm']))
        if p.length_mm < sum(p.flares()): raise ValueError('target fb needs a port shorter than its flares')
    raise RuntimeError(f'length search did not converge: {hist}')
