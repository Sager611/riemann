r"""v2_cegar_row.py (copy of open3b/ple_dcegar.py, output path moved to ple3/aws/v2c; ROW env = 'r,A,B' places the contacts) - pool-based CEGAR (cex4 dcegar style) against the patch LIST extension PLE(beta = 1/4, T) at r = 1/3, or against V2.
S = contacts + seed (diam <= 1, in Omega_3).  Loop: colour S by SAT — MODE ple: exterior (|b| <= 1/4) frozen to its Voronoi colour,
patch from lists {0..4} minus colours of exterior T-neighbours; MODE v2: every point in {vor, 3, 4}.  UNSAT => obstruction (saved).
SAT => kill point z from a pool of admissible candidates (|z - y| <= 1 for all y in S, z in Omega_3): z cannot be coloured without
recolouring S, i.e. z is T-far from some point of EVERY colour z may take (ple: exterior z may take only vor(z); patch z any of 0..4;
v2: {vor(z), 3, 4}).  Best candidate by score = min over its allowed colours of max distance to that class; SLSQP polish of the top
candidates when none reaches T.  STALL when nothing reaches T.  Usage: ple_dcegar.py MODE T MAXPTS SEED START|none [NPOOL]"""
import sys, time, os
import numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
MODE, T, MAXPTS, SEED, START = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
NPOOL = int(sys.argv[6]) if len(sys.argv) > 6 else 30000
rng = np.random.default_rng(SEED); B2 = 1 / 16
def canon(Y):
    """rotate a set so that its first three points (contacts) lie in the x1x2-plane with p_0 at angle 90 deg"""
    sys.path.insert(0, 'Borsuk/agents/ple3'); import xlib
    Pc, Wb, Pb = xlib.frame(Y, [0, 1, 2]); Z = np.c_[Y @ Wb, Y @ Pb]
    a = np.arctan2(Z[0, 1], Z[0, 0]); c, s_ = np.cos(np.pi / 2 - a), np.sin(np.pi / 2 - a)
    Z[:, :2] = Z[:, :2] @ np.array([[c, s_], [-s_, c]])
    e1, e2 = Z[1, :2] - Z[0, :2], Z[2, :2] - Z[0, :2]
    if e1[0] * e2[1] - e1[1] * e2[0] < 0: Z[:, 0] *= -1        # orientation: keep p_1 counter-clockwise
    return Z
if START != 'none':
    S0 = np.load(START)[:, :4]
    if not os.environ.get('ROW'): pass
    S0 = canon(S0); RR = float((S0[0] ** 2).sum()); P = S0[:3].copy()
elif os.environ.get('ROW'):
    rr_, A_, B_ = [float(t) for t in os.environ['ROW'].split(',')]; RR = rr_
    ang = np.radians([90, 90 + A_, 90 + A_ + B_]); P = np.c_[np.sqrt(RR) * np.cos(ang), np.sqrt(RR) * np.sin(ang), np.zeros((3, 2))]
else:
    RR = 1 / 3; ang = np.radians([90, 210, 330]); P = np.c_[np.sqrt(RR) * np.cos(ang), np.sqrt(RR) * np.sin(ang), np.zeros((3, 2))]
R = np.sqrt(RR)
import os as _os2
_os2.makedirs('Borsuk/agents/ple3/aws/v2c', exist_ok=True)
OUT = f'Borsuk/agents/ple3/aws/v2c/v2c_{MODE}_T{T}_s{SEED}_{_os2.environ.get("ROW", "crux").replace(",", "_")}.npy'
def vor(Y): v = np.argmin(((Y[:, None, :2] - P[None, :, :2]) ** 2).sum(-1), 1); return v
S = P.copy() if START == 'none' else S0
if not np.allclose(S[:3], P, atol=1e-9): raise SystemExit('contacts first')
print('r =', RR, 'contacts', np.round(P[:, :2], 4).tolist(), flush=True)
if os.environ.get('NOTIE') and START != 'none':
    pass
def colour(S):
    n = len(S); v = vor(S); v[:3] = [0, 1, 2]; ext = (S[:, 2:] ** 2).sum(1) <= B2; ext[:3] = True
    D2 = ((S[:, None] - S[None]) ** 2).sum(-1); far = D2 >= T * T - 1e-12; np.fill_diagonal(far, False)
    s = Cadical153(); V = lambda i, c: int(5 * i + c + 1)
    dcell = ((S[:, None, :2] - P[None, :, :2]) ** 2).sum(-1); cl = [set(np.flatnonzero(dcell[i] <= dcell[i].min() + 1e-9).tolist()) for i in range(n)]
    for i in range(n):
        if MODE == 'v2': al = cl[i] | {3, 4}          # closed cells: a tie point may take either part's colour
        elif ext[i]: al = {int(v[i])}
        else: al = set(range(5)) - {int(v[j]) for j in np.flatnonzero(far[i] & ext)}
        if i < 3: al = {i} if MODE == 'ple' else {i, 3, 4}
        if not al: s.delete(); return None
        s.add_clause([V(i, c) for c in sorted(al)])
        for c in range(5):
            if c not in al: s.add_clause([-V(i, c)])
    I, J = np.nonzero(np.triu(far, 1))
    for i, j in zip(I, J):
        for c in range(5): s.add_clause([-V(i, c), -V(j, c)])
    if not s.solve(): s.delete(); return None
    m = set(t for t in s.get_model() if t > 0); s.delete()
    return np.array([[c for c in range(5) if V(i, c) in m][0] for i in range(n)])
def in_omega(Z): return ((Z ** 2).sum(1) <= RR) & (((Z[:, None] - P[None]) ** 2).sum(-1) <= 1).all(1)
def new_pool(S, n):
    out = []
    while sum(len(o) for o in out) < n:
        d = rng.normal(size=(4 * n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
        Z = d * (R * rng.uniform(0, 1, 4 * n) ** 0.25)[:, None]
        Z = Z[in_omega(Z)]; Z = Z[(((Z[:, None] - S[None]) ** 2).sum(-1) <= 1).all(1)]
        out.append(Z)
        if len(out) > 20: break
    return np.vstack(out)[:n] if out else np.zeros((0, 4))
def allowed_of(Z):
    v = vor(Z); ext = (Z[:, 2:] ** 2).sum(1) <= B2
    return v, ext
def tie(Z):
    d = np.sort(((Z[:, None, :2] - P[None, :, :2]) ** 2).sum(-1), 1); return d[:, 1] - d[:, 0] < 1e-6
def scores(Z, S, col):
    D = np.sqrt(((Z[:, None] - S[None]) ** 2).sum(-1)); v, ext = allowed_of(Z)
    cm = np.full((len(Z), 5), 0.0)
    for c in range(5):
        m = col == c
        if m.any(): cm[:, c] = D[:, m].max(1)
    sc = np.empty(len(Z))
    for i in range(len(Z)):
        if MODE == 'v2': al = [int(v[i]), 3, 4]
        elif ext[i]: al = [int(v[i])]
        else: al = list(range(5))
        sc[i] = cm[i, al].min()
    sc[tie(Z)] = -1
    sc[D.min(1) < 1e-3] = -1          # no (near-)duplicates of existing points
    return sc
C = new_pool(S, NPOOL); t0 = time.time(); stall = 0
print(f'start n {len(S)}, pool {len(C)}, MODE {MODE}, T {T}', flush=True)
while len(S) < MAXPTS:
    col = colour(S)
    if col is None: print(f'UNSAT at n {len(S)}: obstruction saved', flush=True); np.save(OUT, S); break
    if len(C) < 2000: C = np.vstack([C, new_pool(S, NPOOL)]) if len(C) else new_pool(S, NPOOL)
    sc = scores(C, S, col); best = int(np.argmax(sc)); z = C[best]; sbest = sc[best]
    if sbest < T:            # polish the top candidates
        for i in np.argsort(-sc)[:8]:
            z0 = C[i]; v0, e0 = allowed_of(z0[None]); k = int(v0[0])
            al = [k, 3, 4] if MODE == 'v2' else ([k] if e0[0] else list(range(5)))
            def f(z, al=al):
                d = np.sqrt(((S - z) ** 2).sum(1)); return -min(d[col == c].max() if (col == c).any() else 0 for c in al)
            cs = [{'type': 'ineq', 'fun': lambda z: np.r_[RR - z @ z, 1 - ((z[None] - P) ** 2).sum(1), 1 - ((S - z) ** 2).sum(1)]}]
            if MODE == 'ple':
                cs.append({'type': 'ineq', 'fun': (lambda z, e=e0[0]: np.r_[(B2 - z[2:] @ z[2:]) if e else (z[2:] @ z[2:] - B2 - 1e-9)])})
            dW = lambda z, k=k: ((z[:2][None] - P[:, :2]) ** 2).sum(1)
            cs.append({'type': 'ineq', 'fun': lambda z, k=k: np.array([dW(z)[j] - dW(z)[k] - 1e-6 for j in range(3) if j != k])})   # strictly inside a cell: no ties
            r = minimize(f, z0, constraints=cs, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
            ok = min(c['fun'](r.x).min() for c in cs) >= -1e-10
            if ok and -r.fun > sbest and np.sqrt(((S - r.x) ** 2).sum(1)).min() >= 1e-3: sbest, z = -r.fun, r.x
    if sbest < T:
        stall += 1; C = new_pool(S, NPOOL)
        if stall >= 3: print(f'STALL at n {len(S)} (best score {sbest:.5f})', flush=True); break
        continue
    stall = 0; S = np.vstack([S, z]); C = C[((C - z) ** 2).sum(1) <= 1]
    if len(S) % 10 == 0: print(f'n {len(S)}, pool {len(C)}, last score {sbest:.5f}, {time.time() - t0:.0f}s', flush=True)
    np.save(OUT, S)
col = colour(S)
print(f'FINAL n {len(S)}: {MODE} {"UNSAT" if col is None else "SAT"}; diameter {np.sqrt(((S[:, None] - S[None]) ** 2).sum(-1)).max():.6f}', flush=True)
np.save(OUT, S)
