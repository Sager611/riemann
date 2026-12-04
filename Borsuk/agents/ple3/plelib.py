"""plelib.py - shared helpers for ple3 (patch list extension on the Open3 row).  Coordinates: x = (u, b), u in W = span(contacts),
b in Pi = W^perp; contacts first three points.  NUMERICAL tools (float); exact checks elsewhere."""
import json, math
import numpy as np
from fractions import Fraction
def load(f):
    if f.endswith('.json'):
        d = json.load(open(f))
        if 'SCALE' in d: return (np.array(d['points'], float) / d['SCALE'])[:, :4]
        return np.array([[float(Fraction(v)) for v in p] for p in d['points']])[:, :4]
    return np.load(f)[:, :4]
def frame(X):
    """rotate X so that the first three points (contacts) span the x1x2-plane; returns Z (n x 4), u = Z[:, :2], b = Z[:, 2:]."""
    Pc = X[:3]; Wb = np.linalg.qr(Pc[:2].T)[0]
    Pb = np.linalg.svd(np.eye(4) - Wb @ Wb.T)[0][:, :2]
    Z = np.c_[X @ Wb, X @ Pb]
    a = math.atan2(Z[0, 1], Z[0, 0]); c, s = math.cos(math.pi / 2 - a), math.sin(math.pi / 2 - a)
    Z[:, :2] = Z[:, :2] @ np.array([[c, s], [-s, c]])
    e1, e2 = Z[1, :2] - Z[0, :2], Z[2, :2] - Z[0, :2]
    if e1[0] * e2[1] - e1[1] * e2[0] < 0: Z[:, 0] *= -1
    return Z
class Setup:
    def __init__(self, Z, T2=0.998001, beta=0.25, tie=1e-9, thick=0.05):
        self.Z = Z; n = len(Z); self.n = n; self.T2 = T2; self.beta = beta
        self.P = Z[:3, :2].copy(); self.r = float((Z[:3] ** 2).sum(1).max())
        u, b = Z[:, :2], Z[:, 2:]; self.u, self.b = u, b
        self.bn = np.linalg.norm(b, axis=1); self.phi = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
        d = ((u[:, None, :] - self.P[None]) ** 2).sum(2); self.dW = d
        self.closed = d <= d.min(1, keepdims=True) + tie          # closed W-Voronoi cells
        self.thick = d <= d.min(1, keepdims=True) + thick         # thickened cells (L2')
        self.vor = np.argmin(d, 1); self.vor[:3] = [0, 1, 2]
        self.closed[:3] = np.eye(3, dtype=bool)
        self.patch = self.bn ** 2 > beta ** 2; self.patch[:3] = False
        sq = (Z * Z).sum(1); D2 = sq[:, None] + sq[None, :] - 2.0 * (Z @ Z.T); np.maximum(D2, 0, out=D2); self.D2 = D2
        self.far = D2 >= T2 - 1e-12; np.fill_diagonal(self.far, False)
        self.diam2 = D2.max()
        ext = ~self.patch
        # exterior colouring: Voronoi (tie rule: smallest index)
        self.L = {}
        for i in np.flatnonzero(self.patch):
            self.L[int(i)] = set(range(5)) - set(self.vor[self.far[i] & ext].tolist())
        # exterior properness check
        E = np.flatnonzero(ext)
        sub = self.far[np.ix_(E, E)] & (self.vor[E][:, None] == self.vor[E][None, :])
        self.ext_bad = int(np.triu(sub, 1).sum())
        pidx = np.flatnonzero(self.patch); self.pidx = pidx
        same = (self.closed[:, None, :] & self.closed[None, :, :]).any(2)
        self.same = same
        F = self.far[np.ix_(pidx, pidx)]
        self.Q = pidx[(F & same[np.ix_(pidx, pidx)]).any(1)]   # conflicted: same closed cell T-far patch partner
def ple_sat(S, mode='ple', idx=None):
    """PLE (lists L) or V2 (lists closed cells + {3,4}) on the patch; returns colouring dict or None."""
    from pysat.solvers import Cadical153
    pidx = S.pidx if idx is None else idx
    V = lambda i, c: int(5 * i + c + 1); s = Cadical153()
    for i in pidx:
        al = S.L[int(i)] if mode == 'ple' else (set(np.flatnonzero(S.closed[i]).tolist()) | {3, 4})
        if mode == 'v2': al &= S.L[int(i)] | set()  # v2 lists are a subset of PLE lists? keep only allowed
        if not al: s.delete(); return None
        s.add_clause([V(i, c) for c in sorted(al)])
        for c in range(5):
            if c not in al: s.add_clause([-V(i, c)])
    pset = set(int(i) for i in pidx)
    I, J = np.nonzero(np.triu(S.far, 1))
    for i, j in zip(I, J):
        if int(i) in pset and int(j) in pset:
            for c in range(5): s.add_clause([-V(i, c), -V(j, c)])
    ok = s.solve()
    if not ok: s.delete(); return None
    m = set(t for t in s.get_model() if t > 0); s.delete()
    return {int(i): [c for c in range(5) if V(i, c) in m][0] for i in pidx}
