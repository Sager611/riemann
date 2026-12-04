r"""gen_eval.py - (NUMERICAL) random saturated admissible sets on a row configuration, biased to near-poles and rim points (the
ingredients of short conflicted pairs), and evaluation of the rules ARC (fixed 120-deg arcs), GARC (O-arc + flexible split) and
HALF (half-plane + 2-SAT), plus PLE SAT when a rule fails everywhere.  Prints per-set valid-alpha counts and the minimum.
usage: gen_eval.py r A B NSETS NPTS SEED"""
import sys, os, math; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from pysat.solvers import Minisat22
r_, A_, B_, NS, NP, SEED = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rng = np.random.default_rng(SEED); R = math.sqrt(r_); T2 = 0.998001; beta = 0.25
ang = np.radians([90, 90 + A_, 90 + A_ + B_]); P = np.c_[R * np.cos(ang), R * np.sin(ang)]; P4 = np.c_[P, np.zeros((3, 2))]
def smax2(U):
    v = r_ - (U ** 2).sum(1)
    for p in P: v = np.minimum(v, 1 - ((U - p) ** 2).sum(1))
    return v
def sample(n):
    out = []
    while sum(len(o) for o in out) < n:
        m = 4 * n; kind = rng.integers(0, 3, m)
        U = np.where(kind[:, None] == 0, rng.normal(scale=0.05, size=(m, 2)),
            np.where(kind[:, None] == 1, (P[rng.integers(0, 3, m)] * rng.uniform(0.6, 1.0, (m, 1))) + rng.normal(scale=0.08, size=(m, 2)),
                     rng.uniform(-R, R, (m, 2))))
        s2 = smax2(U); ok = s2 > beta ** 2; U, s2 = U[ok], s2[ok]; kind = kind[ok]
        frac = np.where(kind == 0, rng.uniform(0.9, 1.0, len(U)), np.where(kind == 1, rng.uniform(0.0, 1.0, len(U)), rng.uniform(0.3, 1.0, len(U))))
        s = np.sqrt(beta ** 2 + frac * (s2 - beta ** 2)); th = rng.uniform(0, 2 * np.pi, len(U))
        Z = np.c_[U, s * np.cos(th), s * np.sin(th)]
        ext = rng.random(len(U)) < 0.15     # some exterior points too
        se = np.sqrt(np.minimum(s2[ext], beta ** 2)) * rng.uniform(0, 1, ext.sum()); te = rng.uniform(0, 2 * np.pi, ext.sum())
        Z[ext, 2], Z[ext, 3] = se * np.cos(te), se * np.sin(te)
        out.append(Z)
    return np.vstack(out)[:n]
def analyse(X):
    n = len(X); U = X[:, :2]; bn2 = (X[:, 2:] ** 2).sum(1); patch = bn2 > beta ** 2; patch[:3] = False
    d = ((U[:, None, :] - P[None]) ** 2).sum(2); C = d <= d.min(1, keepdims=True) + 1e-9; C[:3] = np.eye(3, dtype=bool)
    vor = np.argmin(d, 1); vor[:3] = [0, 1, 2]
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); far = D2 >= T2 - 1e-12; np.fill_diagonal(far, False)
    same = (C[:, None, :] & C[None, :, :]).any(2); pp = patch[:, None] & patch[None, :]
    Qm = (far & same & pp).any(1); Q = np.flatnonzero(Qm)
    phi = np.degrees(np.arctan2(X[:, 3], X[:, 2])) % 360
    I, J = np.nonzero(np.triu(far & (Qm[:, None] & Qm[None, :]), 1))
    return dict(far=far, same=same, Q=Q, phi=phi, I=I, J=J, patch=patch, vor=vor)
GRID = np.arange(0, 360, 1.0)
def arc(a):
    phi, I, J, same = a['phi'], a['I'], a['J'], a['same']; val = 0
    for al in GRID:
        rel = (phi - al + 60) % 360; cls = np.where(rel < 120, 0, np.where(rel < 240, 3, 4))
        ci, cj = cls[I], cls[J]; bad = ((ci == cj) & (ci > 0)) | ((ci == 0) & (cj == 0) & same[I, J])
        val += int(not bad.any())
    return val
def half(a):
    phi, I, J, same, Q = a['phi'], a['I'], a['J'], a['same'], a['Q']
    if len(Q) == 0: return len(GRID)
    k = {int(q): t + 1 for t, q in enumerate(Q)}; val = 0
    for al in GRID[::2]:
        hf = ((phi - al) % 360) < 180; s = Minisat22()
        for i, j in zip(I, J):
            if hf[i] == hf[j]: s.add_clause([k[int(i)], k[int(j)]])
            if same[i, j]: s.add_clause([-k[int(i)], -k[int(j)]])
        val += 2 * int(s.solve()); s.delete()
    return val
mins = {'arc': 999, 'half': 999}; stats = []
for t in range(NS):
    X = P4.copy(); Cn = sample(6000)
    Cn = Cn[(((Cn[:, None] - P4[None]) ** 2).sum(-1) <= 1).all(1)]
    while len(X) < NP and len(Cn):
        z = Cn[rng.integers(len(Cn))]; X = np.vstack([X, z]); Cn = Cn[((Cn - z) ** 2).sum(1) <= 1]
    a = analyse(X); va = arc(a); vh = half(a) if va < len(GRID) else len(GRID)
    nshort = 0
    for i, j in zip(a['I'], a['J']):
        dd = abs(a['phi'][i] - a['phi'][j]) % 360; dd = min(dd, 360 - dd)
        if dd < 120: nshort += 1
    stats.append((va, vh, len(a['Q']), nshort))
    mins['arc'] = min(mins['arc'], va); mins['half'] = min(mins['half'], vh)
    if va < 300 or vh < 360:
        print(f'set {t}: n {len(X)} |Q| {len(a["Q"])} Q-edges {len(a["I"])} short {nshort}: ARC {va}/360 HALF {vh}/360', flush=True)
        np.save(os.path.join(os.path.dirname(__file__), 'out', f'ge_r{r_}_{A_}_{B_}_s{SEED}_{t}.npy'), X)
st = np.array(stats)
print(f'r {r_} A {A_} B {B_}: {NS} sets of {NP} pts: ARC min {mins["arc"]}/360 mean {st[:,0].mean():.1f}; HALF min {mins["half"]}/360; mean |Q| {st[:,2].mean():.1f}, sets with short Q-edges {int((st[:,3]>0).sum())}', flush=True)
