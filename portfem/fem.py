"""Axisymmetric Helmholtz finite elements for loudspeaker ports.

Solves the linear wave equation (frequency domain, P2 triangles, rotational symmetry about x) in the
air of a box, its port and the room outside. A piston drives the air; the room is closed by an exact
Dirichlet-to-Neumann map on a sphere (or a hemisphere on a rigid wall), so nothing about end
corrections is assumed: they come out of the geometry.

Coordinates: x along the axis, y = radius, metres. Time convention exp(+i w t).
"""
import numpy as np
import shapely
from shapely.geometry import Point, box
from shapely.geometry.polygon import orient
import gmsh
from threadpoolctl import threadpool_limits
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from scipy.special import eval_legendre, spherical_jn, spherical_yn
from skfem import MeshTri, Basis, FacetBasis, ElementTriP2, BilinearForm, LinearForm, asm

RHO, C = 1.204, 343.0                          # air at 20 C: kg/m^3, m/s

# ------------------------------------------------------------------ mesh
def mesh_of(fluid, h_of):
    """Triangulate a shapely polygon in the r >= 0 half-plane with gmsh. h_of(x, r) is the local size;
    a size_field() result is handed to gmsh as native fields, any other callable as a size callback."""
    fluid = shapely.set_precision(fluid, 1e-9)    # merge near-duplicate vertices (a circle's own vertex at a cut)
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); gmsh.model.add('m')
    tag_at = {}
    def loop(coords):
        cs = list(coords)[:-1]
        pts = [gmsh.model.geo.addPoint(x, y, 0, h_of(x, y)) for x, y in cs]
        tag_at.update(zip(cs, pts))
        ls = [gmsh.model.geo.addLine(pts[i], pts[(i+1) % len(pts)]) for i in range(len(pts))]
        return gmsh.model.geo.addCurveLoop(ls)
    try:
        loops = [loop(fluid.exterior.coords)]+[loop(r.coords) for r in fluid.interiors]
        gmsh.model.geo.addPlaneSurface(loops); gmsh.model.geo.synchronize()
        for k in ('MeshSizeExtendFromBoundary', 'MeshSizeFromPoints', 'MeshSizeFromCurvature'): gmsh.option.setNumber('Mesh.'+k, 0)
        if hasattr(h_of, 'install'): h_of.install(tag_at)
        else: gmsh.model.mesh.setSizeCallback(lambda dim, tag, x, y, z, lc: h_of(x, y))
        gmsh.option.setNumber('Mesh.Algorithm', 6)
        gmsh.model.mesh.generate(2)
        tags, xyz, _ = gmsh.model.mesh.getNodes(); xyz = xyz.reshape(-1, 3)[:, :2]
        _, el = gmsh.model.mesh.getElementsByType(2)
    finally:
        gmsh.finalize()
    idx = {t: i for i, t in enumerate(tags)}
    tri = np.array([idx[t] for t in el]).reshape(-1, 3)
    used = np.unique(tri); remap = -np.ones(len(xyz), int); remap[used] = np.arange(len(used))
    return MeshTri(xyz[used].T.copy(), remap[tri].T.copy())

def corners(fluid, min_turn_deg=20.0):
    """Re-entrant corners of the air region (sharp lips, wall ends): where the acoustic field is singular."""
    out = []
    p = orient(fluid, 1.0)                                    # air on the left of every ring
    for ring in [p.exterior]+list(p.interiors):
        P = np.asarray(ring.coords)[:-1]
        e1, e2 = P-np.roll(P, 1, 0), np.roll(P, -1, 0)-P
        turn = np.degrees(np.arctan2(e1[:, 0]*e2[:, 1]-e1[:, 1]*e2[:, 0], (e1*e2).sum(1)))
        out += [q for q, t in zip(P, turn) if t < -min_turn_deg and q[1] > 1e-9]
    return np.array(out).reshape(-1, 2)

def size_field(h_fine, h_box, h_far, fine_zone, box_zone, fluid=None, corner_frac=1/8, grade=0.25):
    """Local mesh size: h_fine in fine_zone, h_box in box_zone, h_far elsewhere (zones: shapely shapes,
    their bounding boxes are used); with `fluid`, graded down to corner_frac*h_fine at its re-entrant
    corners with slope `grade`."""
    zones = [(z.bounds, hz) for z, hz in ((fine_zone, h_fine), (box_zone, h_box)) if z is not None]
    cs = corners(fluid) if fluid is not None else np.zeros((0, 2))
    h0 = corner_frac*h_fine
    def h(x, y):
        hh = h_far
        for (x0, y0, x1, y1), hz in zones:
            if x0 <= x <= x1 and y0 <= y <= y1: hh = min(hh, hz)
        if len(cs): hh = min(hh, h0+grade*np.sqrt(((cs-(x, y))**2).sum(1).min()))
        return hh
    def install(tag_at):                           # the same size as gmsh fields: C++ speed, no Python per node
        F = gmsh.model.mesh.field; ids = []
        for (x0, y0, x1, y1), hz in zones:
            i = F.add('Box'); ids.append(i)
            for k, v in dict(VIn=hz, VOut=h_far, XMin=x0, XMax=x1, YMin=y0, YMax=y1, ZMin=-1, ZMax=1).items(): F.setNumber(i, k, v)
        if len(cs):
            pts = np.array(list(tag_at)); tags = list(tag_at.values())
            near = [tags[int(np.argmin(((pts-c)**2).sum(1)))] for c in cs]
            d = F.add('Distance'); F.setNumbers(d, 'PointsList', near)
            i = F.add('MathEval'); F.setString(i, 'F', f'{h0}+{grade}*F{d}'); ids.append(i)
        i = F.add('MathEval'); F.setString(i, 'F', f'{h_far}'); ids.append(i)
        m = F.add('Min'); F.setNumbers(m, 'FieldsList', ids); F.setAsBackgroundMesh(m)
    h.install = install
    return h

def circle(c, r): return Point(c, 0).buffer(r, quad_segs=max(16, int(np.ceil(r/0.004))))
HALF = box(-10, 0, 10, 10)                         # the r >= 0 half-plane

# ------------------------------------------------------------------ solver
@BilinearForm
def _stiff(u, v, w): return (u.grad[0]*v.grad[0]+u.grad[1]*v.grad[1])*w.x[1]
@BilinearForm
def _mass(u, v, w): return u*v*w.x[1]
@LinearForm
def _load(v, w): return v*w.x[1]

def _h2(n, z, d=False): return spherical_jn(n, z, d)-1j*spherical_yn(n, z, d)   # outgoing for exp(+i w t)

def sphere_facets(mesh, c, R):
    """Boundary facets on the sphere: midpoint at radius R and running tangentially (an interior facet
    or a tube wall that happens to cross radius R must not get the radiation condition)."""
    bf = mesh.boundary_facets(); a, b = mesh.p[:, mesh.facets[0, bf]], mesh.p[:, mesh.facets[1, bf]]
    mid = 0.5*(a+b)-[[c], [0]]; rho = np.hypot(*mid); t = b-a
    tang = np.abs((t*mid).sum(0))/(np.hypot(*t)*rho) < 0.05
    return bf[(np.abs(rho-R) < 1e-3*R) & tang]

class Model:
    """p'' + k^2 p = 0 in the air; a piston (unit normal velocity) on the boundary facets where
    piston(x) is true; outgoing waves on a sphere centered on the axis at x = sphere_c, or on a
    hemisphere x >= sphere_c when the air ends on a rigid wall there (detected automatically)."""
    def __init__(self, mesh, piston, sphere_c, sphere_r, nmodes=40):
        self.basis = Basis(mesh, ElementTriP2())
        self.K, self.M = asm(_stiff, self.basis), asm(_mass, self.basis)
        fs = FacetBasis(mesh, self.basis.elem, facets=sphere_facets(mesh, sphere_c, sphere_r), intorder=8)
        fp = FacetBasis(mesh, self.basis.elem, facets=mesh.facets_satisfying(piston))
        self.Bs, self.bp = asm(_mass, fs), asm(_load, fp)
        self.R = sphere_r; self.area = 2*np.pi*self.bp.sum()     # piston area = 2 pi * int r ds
        self.ndof = self.basis.N
        # exact DtN for the Legendre modes: -dp/dr = -k h_n'(kR)/h_n(kR) p_n. Written as Bayliss-Turkel 1
        # for every mode (the Bs term) plus a rank-1 correction per mode; modes above nmodes keep BT1.
        mid = mesh.p[:, mesh.facets[:, fs.find]].mean(1)
        self.half = bool(np.all(mid[0]-sphere_c > -1e-3*sphere_r))
        self.n = np.arange(2 if self.half else 1, nmodes+1, 2 if self.half else 1)
        ct = lambda w: (w.x[0]-sphere_c)/np.hypot(w.x[0]-sphere_c, w.x[1])
        g = [asm(LinearForm(lambda v, w, n=n: v*eval_legendre(n, ct(w))*w.x[1]), fs) for n in self.n]
        self.G = csc_matrix(np.array(g).T)          # P2 facet assembly leaves ~1e-17 dust on off-facet dofs: drop it
        self.G.data[np.abs(self.G.data) < 1e-12*np.abs(self.G.data).max()] = 0; self.G.eliminate_zeros()
        self.alpha = (2*self.n+1)/(self.R**2 if self.half else 2*self.R**2)  # 1/||P_n||^2 over the (hemi)sphere
        # one sparsity pattern for every frequency: K, M, Bs and the dense sphere block as data vectors on it
        self._b = np.unique(self.G.indices); nb = len(self._b)
        blk = csc_matrix((np.ones(nb*nb), (np.repeat(self._b, nb), np.tile(self._b, nb))), shape=self.K.shape)
        self._P = (abs(self.K)+abs(self.M)+abs(self.Bs)+blk).tocsc(); self._P.sort_indices()
        key = lambda X: (np.repeat(np.arange(X.shape[1]), np.diff(X.indptr)).astype(np.int64)*X.shape[0]+X.indices)
        kp = key(self._P)
        def on_p(X):
            X = X.tocsc(); X.sum_duplicates(); X.sort_indices(); out = np.zeros(self._P.nnz)
            out[np.searchsorted(kp, key(X))] = X.data; return out
        self._Kd, self._Md, self._Bd = on_p(self.K), on_p(self.M), on_p(self.Bs)
        self._blk = np.searchsorted(kp, np.tile(self._b, nb).astype(np.int64)*self.ndof+np.repeat(self._b, nb))
        self._Gb = self.G[self._b].toarray()
        self._dust = 1e-14*np.abs(self._Kd).max()
    def A(self, f):
        """System matrix at frequency f (Hz)."""
        k = 2*np.pi*f/C; kR = k*self.R; bt1 = 1j*k+1/self.R
        dtn = -k*_h2(self.n, kR, True)/_h2(self.n, kR)
        with np.errstate(all='ignore'): D = (self._Gb*(self.alpha*(dtn-bt1)))@self._Gb.T   # OpenBLAS raises false FP flags
        D[np.abs(D) < self._dust] = 0                    # round-off dust: denormals in the LU slow it ~100x
        data = self._Kd-k**2*self._Md+bt1*self._Bd+0j; data[self._blk] += D.ravel()
        return csc_matrix((data, self._P.indices, self._P.indptr), shape=self._P.shape)
    def z(self, f):
        """Acoustic impedance the piston sees: mean pressure / volume velocity (Pa s/m^3)."""
        with threadpool_limits(1, 'blas'):            # SuperLU's many tiny BLAS calls: threads only thrash (50x slower)
            p = splu(self.A(f), permc_spec='MMD_AT_PLUS_A').solve(1j*2*np.pi*f*RHO*self.bp)
        return (self.bp @ p)/self.bp.sum()/self.area
    def peak(self, f_lo, f_hi, n=9, tol=1e-7, max_solves=30):
        """Frequency of the |Z| maximum in (f_lo, f_hi): AAA rational fit of n samples, then samples
        at the predicted peak until it stops moving (every sample is a full solve)."""
        fs = list(f_lo+(f_hi-f_lo)*(1-np.cos(np.pi*(np.arange(n)+.5)/n))/2); zs = [self.z(f) for f in fs]
        def fit_peak():
            r = aaa(np.array(fs), np.array(zs))
            g = np.linspace(f_lo, f_hi, 4001); i = int(np.argmax(np.abs(r(g))))
            if not 0 < i < len(g)-1: raise ValueError(f'|Z| peaks at the edge of {f_lo:.1f}-{f_hi:.1f} Hz')
            a, b = g[i-1], g[i+1]; gr = (np.sqrt(5)-1)/2
            while b-a > 1e-10*g[i]:                      # golden search on the cheap rational
                c, d = b-gr*(b-a), a+gr*(b-a)
                if abs(r(c)) > abs(r(d)): b = d
                else: a = c
            return r, 0.5*(a+b)
        r, f1 = fit_peak()
        while len(fs) < max_solves:                      # converged: the fit predicted Z at its own peak
            # Reuse a solved peak so aaa never divides by the distance between identical samples.
            if f1 in fs:
                if abs(r(f1)/zs[fs.index(f1)]-1) < 1e-6:
                    return float(f1)
                raise RuntimeError('peak fit disagrees with a previous solve')
            z1 = self.z(f1); ok = abs(r(f1)/z1-1) < 1e-6  # and one more sample there does not move it
            fs.append(f1); zs.append(z1); r, f2 = fit_peak()
            if ok and abs(f2-f1) < tol*f2: return float(f2)
            f1 = f2
        raise RuntimeError('peak did not converge')

def aaa(x, y, tol=1e-11, mmax=30):
    """AAA rational approximant (Nakatsukasa, Sete & Trefethen 2018) of samples y(x); returns r(x)."""
    J = np.ones(len(x), bool); zj, fj = [], []; R = np.full(len(x), y.mean())
    for _ in range(min(mmax, len(x)-1)):
        j = int(np.argmax(np.abs(y-R)*J)); zj.append(x[j]); fj.append(y[j]); J[j] = False
        Cm = 1/(x[J, None]-np.array(zj)[None])
        Lw = y[J, None]*Cm-Cm*np.array(fj)[None]
        w = np.linalg.svd(Lw, full_matrices=False)[2][-1].conj()
        R = y.copy(); R[J] = (Cm*(w*fj)).sum(1)/(Cm*w).sum(1)
        if np.max(np.abs(y-R)) <= tol*np.max(np.abs(y)): break
    zj, fj = np.array(zj), np.array(fj)
    def r(t):
        t = np.atleast_1d(np.asarray(t, float)); D = t[:, None]-zj[None]
        hit = np.isclose(D, 0, atol=1e-14*np.abs(zj).max())
        D[hit] = 1; Cm = 1/D; out = (Cm*(w*fj)).sum(1)/(Cm*w).sum(1)   # no BLAS: its spurious FP flags warn
        rows, cols = np.nonzero(hit); out[rows] = fj[cols]
        return out if out.size > 1 else out[0]
    return r
