#!/usr/bin/env python3
"""beta5.py (copied from agents/crux/crux_beta3.py by crux3) - beta5 bracket of an outer body (self-contained; pysat CaDiCaL, optional tabucol binary).

Body: Omega_3(T) = B(0, R) cap_i B(P_i, 1) [cap frame |x3| <= 1/2, x4 <= 1/2], T = P_1, P_2, P_3 on the circle of radius
R = sqrt(r) in the (x1, x2)-plane at angles 0, A12, A12 + A23 (degrees).  Samples: boundary rays + support points.
CEGAR at each threshold: colour a working subset (far graph: pairs at distance >= thr) with CaDiCaL (time-limited),
extend greedily to all samples, add the uncoloured ones, repeat.  UNSAT = beta5(sample) >= thr (exact-able certificate);
COL = 5-colourable sample at thr (no bound on the continuum).
Usage: crux_beta2.py R A12 A23 FRAME NRAY NSUP SEED THR1,THR2,... [OUTPREFIX]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
inst = json.load(open(sys.argv[1])); r = inst['r']
NRAY, NSUP, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); thrs = [float(t) for t in sys.argv[5].split(',')]
OUTP = sys.argv[6] if len(sys.argv) > 6 else None
R = np.sqrt(r); rng = np.random.default_rng(seed)
P = np.array(inst['centers'], float)
cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
CYL = [(np.array(c[:2], float), float(c[2])) for c in inst.get('cyl', [])]   # |x[2:4] - c| <= rho
info = {'inst': sys.argv[1]}

def boundary(N):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s = np.full(N, R)
    for p in P:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
    for n, c in cuts:
        dn = d @ n; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
    for cc, rho in CYL:
        db = d[:, 2:4]; A = np.sum(db * db, 1); B = db @ cc; C = cc @ cc - rho * rho
        disc = np.maximum(B * B - A * C, 0); smax = np.where(A > 1e-15, (B + np.sqrt(disc)) / np.maximum(A, 1e-15), np.inf)
        s = np.minimum(s, smax)
    return d * s[:, None] * (1 - 1e-12)
def feas(x): return np.r_[r - x @ x, 1 - np.sum((P - x) ** 2, 1), [c - n @ x for n, c in cuts], [rho * rho - np.sum((x[2:4] - cc) ** 2) for cc, rho in CYL]]
S = [boundary(NRAY)]
sup = []
for k in range(NSUP):
    u = rng.normal(size=4); u /= np.linalg.norm(u)
    res = minimize(lambda x: -u @ x, np.zeros(4), jac=lambda x: -u, constraints=[{'type': 'ineq', 'fun': feas}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    if np.min(feas(res.x)) > -1e-10: sup.append(res.x)
if sup: S.append(np.array(sup))
S = np.vstack(S); M = len(S)
info.update({'nsamples': M})

def far_edges(X, thr):
    G = X @ X.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
    iu = np.triu_indices(len(X), 1); m = D2[iu] >= thr * thr
    return iu[0][m], iu[1][m]

import os
TEMPLATE = os.environ.get('TEMPLATE', '')
_Minv = np.linalg.inv(np.vstack([P[:, :3].T, np.ones(4)]))
def forced(x):
    """TEMPLATE=prism: points over the contact tetrahedron (all barycentric mu >= 0) get colour 0 if x4 >= 0 else 1."""
    if TEMPLATE != 'prism': return None
    m = _Minv @ np.r_[x[:3], 1.0]
    if np.min(m) >= -1e-12: return 0 if x[3] >= 0 else 1
    return None
def colour(n, U, V, tl, X=None):
    s = Cadical153(); var = lambda a, c: int(a) * 5 + c + 1
    for a in range(n): s.add_clause([var(a, c) for c in range(5)])
    if X is not None:
        for a in range(n):
            f = forced(X[a])
            if f is not None: s.add_clause([var(a, f)])
    for a, b in zip(U, V):
        for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
    if len(U) and not TEMPLATE: s.add_clause([var(int(U[0]), 0)]); s.add_clause([var(int(V[0]), 1)])
    import threading
    timer = threading.Timer(tl, lambda: s.interrupt()); timer.start()
    ok = s.solve_limited(expect_interrupt=True); timer.cancel()
    if ok is None: return 'TIME', None
    if not ok: return 'UNSAT', None
    m = set(l for l in s.get_model() if l > 0)
    return 'SAT', np.array([next(c for c in range(5) if var(a, c) in m) for a in range(n)])

def cegar(thr, TL=1800, B=150):
    t0 = time.time(); Y = list(rng.choice(M, min(300, M), replace=False))
    while time.time() - t0 < TL:
        X = S[Y]; U, V = far_edges(X, thr)
        st, col = colour(len(X), U, V, max(60, TL - (time.time() - t0)), X)
        if st != 'SAT': return st, len(X), X
        # greedy extension to all samples
        fail = []; Yset = set(int(q) for q in Y)
        order = rng.permutation(M)
        Zarr = np.array(X); zarr = np.array(col)
        for i in order:
            if int(i) in Yset: continue
            d2 = np.sum((Zarr - S[i]) ** 2, 1); bad = set(zarr[d2 >= thr * thr].tolist())
            ok = [c for c in range(5) if c not in bad]
            f = forced(S[i])
            if f is not None: ok = [c for c in ok if c == f]
            if ok:
                Zarr = np.vstack([Zarr, S[i]]); zarr = np.r_[zarr, ok[0]]
            else: fail.append(i)
        if not fail:
            if OUTP: np.save('%s_col_%s.npy' % (OUTP, thr), np.c_[Zarr, zarr])
            return 'COL', len(X), X
        Y.extend(fail[:B])
    return 'TIME', len(Y), S[Y]

for thr in thrs:
    st, n, X = cegar(thr)
    print(json.dumps(dict(info, thr=thr, res=st, n=n)), flush=True)
    if st == 'UNSAT' and OUTP: np.save('%s_unsat_%s.npy' % (OUTP, thr), X)
    if st == 'COL': break
