#!/usr/bin/env python3
"""cex4 R5: sampled beta_5 of the five-contact outer body Omega_5(P) = B(0, sqrt r) cap_i B(p_i, 1).
P: 5 contacts with |p_i|^2 = r (read from JSON key 'P' or 'contacts', or generated: FAM:s:r = extremal family with
nine unit edges and one short edge s between contacts 4, 5, at squared circumradius r).
Samples: NRAY boundary points on random rays from 0 (Omega_5 is convex and contains 0) + NSUP support points.
CEGAR per threshold (far graph: pairs at distance >= thr): colour a working subset with CaDiCaL, extend greedily to all
samples, add the uncoloured ones, repeat.  UNSAT = beta_5(sample) >= thr (certifiable after rounding to rationals);
COL = 5-colourable at thr.  Usage: r5_beta.py SPEC NRAY NSUP SEED THR1,THR2,... [OUTPREFIX] [TL]"""
import sys, json, time, threading, numpy as np
from scipy.optimize import minimize, brentq
from pysat.solvers import Cadical153
spec, NRAY, NSUP, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
thrs = [float(t) for t in sys.argv[5].split(',')]; OUTP = sys.argv[6] if len(sys.argv) > 6 else None
TL = float(sys.argv[7]) if len(sys.argv) > 7 else 1800
rng = np.random.default_rng(seed)

def family(s):
    """5 points: edges all 1 except |p4 - p5| = s; returns P centred at the circumcentre, r."""
    # Gram of differences from p1: e_ij^2 = 1 except (4,5) = s^2 -> Cayley-Menger embedding
    D = np.ones((5, 5)) - np.eye(5); D[3, 4] = D[4, 3] = s * s
    J = np.eye(5) - 1 / 5; Gm = -0.5 * J @ D @ J; w, V = np.linalg.eigh(Gm); w = np.maximum(w, 0)
    X = (V * np.sqrt(w))[:, -4:]
    # circumcentre: solve |x_i - c|^2 equal
    A = 2 * (X[1:] - X[0]); b = (X[1:] ** 2).sum(1) - (X[0] ** 2).sum()
    c = np.linalg.solve(A, b); X = X - c; return X, float((X[0] ** 2).sum())
if spec.startswith('FAM:'):
    _, s_or_r = spec.split(':', 1); tgt = float(s_or_r)
    f = lambda s: family(s)[1] - tgt
    s0 = brentq(f, 0.05, 0.9999); P, r = family(s0); fam_s = s0
elif spec.endswith('.json'):
    J = json.load(open(spec)); P = np.array(J.get('P', J.get('contacts'))); r = float((P ** 2).sum(1).mean()); fam_s = None
    if 'c' in J: pass
else:
    raise ValueError(spec)
R = np.sqrt(r)
# barycentric weights
lam = np.linalg.lstsq(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0], rcond=None)[0]
E = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))[np.triu_indices(5, 1)]
info = {'spec': spec, 'r': round(r, 6), 'lam': [round(float(l), 4) for l in lam], 'edges': [round(float(e), 4) for e in sorted(E)]}
if fam_s is not None: info['short_edge'] = round(fam_s, 6)
if E.max() > 1 + 1e-9 or lam.min() <= 0 or np.abs((P ** 2).sum(1) - r).max() > 1e-9:
    print(json.dumps(dict(info, error='inadmissible'))); sys.exit()

def boundary(N):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s = np.full(N, R)
    for p in P:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - r))
    return d * s[:, None] * (1 - 1e-12)
def feas(x): return np.r_[r - x @ x, 1 - np.sum((P - x) ** 2, 1)]
S = [boundary(NRAY)]; sup = []
for k in range(NSUP):
    u = rng.normal(size=4); u /= np.linalg.norm(u)
    res = minimize(lambda x: -u @ x, np.zeros(4), jac=lambda x: -u, constraints=[{'type': 'ineq', 'fun': feas}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    if np.min(feas(res.x)) > -1e-10: sup.append(res.x)
if sup: S.append(np.array(sup))
S = np.vstack([S[0]] + S[1:] + [P]); M = len(S); info['nsamples'] = M
Dfull = None

def far_edges(X, thr):
    G = X @ X.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
    iu = np.triu_indices(len(X), 1); m = D2[iu] >= thr * thr
    return iu[0][m], iu[1][m]
def colour(n, U, V, tl):
    s = Cadical153(); var = lambda a, c: int(a) * 5 + c + 1
    for a in range(n): s.add_clause([var(a, c) for c in range(5)])
    for a, b in zip(U, V):
        for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
    if len(U): s.add_clause([var(int(U[0]), 0)]); s.add_clause([var(int(V[0]), 1)])
    timer = threading.Timer(tl, lambda: s.interrupt()); timer.start()
    ok = s.solve_limited(expect_interrupt=True); timer.cancel()
    if ok is None: s.delete(); return 'TIME', None
    if not ok: s.delete(); return 'UNSAT', None
    m = set(l for l in s.get_model() if l > 0); s.delete()
    return 'SAT', np.array([next(c for c in range(5) if var(a, c) in m) for a in range(n)])
def cegar(thr, B=150):
    t0 = time.time(); Y = list(rng.choice(M, min(300, M), replace=False))
    while time.time() - t0 < TL:
        X = S[Y]; U, V = far_edges(X, thr)
        st, col = colour(len(X), U, V, max(60, TL - (time.time() - t0)))
        if st != 'SAT': return st, len(X), X
        fail = []; Yset = set(int(q) for q in Y); Zarr = np.array(X); zarr = np.array(col)
        for i in rng.permutation(M):
            if int(i) in Yset: continue
            d2 = np.sum((Zarr - S[i]) ** 2, 1); bad = set(zarr[d2 >= thr * thr].tolist())
            ok = [c for c in range(5) if c not in bad]
            if ok: Zarr = np.vstack([Zarr, S[i]]); zarr = np.r_[zarr, ok[0]]
            else: fail.append(i)
        if not fail:
            if OUTP: np.save('%s_col_%s.npy' % (OUTP, thr), np.c_[Zarr, zarr])
            return 'COL', len(X), X
        Y.extend(fail[:B])
    return 'TIME', len(Y), S[Y]
dmax = 0.0
for i0 in range(0, M, 500):
    B_ = S[i0:i0 + 500]; d2 = (B_ * B_).sum(1)[:, None] + (S * S).sum(1)[None] - 2 * B_ @ S.T; dmax = max(dmax, float(d2.max()))
info['sample_diam'] = round(np.sqrt(dmax), 5)
for thr in thrs:
    st, n, X = cegar(thr)
    print(json.dumps(dict(info, thr=thr, res=st, n=n)), flush=True)
    if st == 'UNSAT' and OUTP: np.save('%s_unsat_%s.npy' % (OUTP, thr), X)
    if st == 'COL': break
