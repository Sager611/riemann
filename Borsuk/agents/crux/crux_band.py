#!/usr/bin/env python3
"""crux_band.py - band CEGAR for the crux body (agent crux): 5-colour samples of Omega_3 (r = 1/3, unit equilateral contacts,
optional frame |x3| <= 1/2, x4 <= 1/2) with edges ONLY for pairs at distance in [T, 1] (one-sided unit band, PAIR.md F3).
Samples: NRAY boundary points, NSUP support points, NINT interior points of the shell |x| >= 0.40 (interior points matter for
band rules: shrinking a far pair can put it into the band).  UNSAT = no band colouring of the sample (exact-able);
COL = band-colourable sample (no bound on the continuum).  Usage: crux_band.py FRAME NRAY NSUP NINT SEED T1,T2,.. [OUTPREFIX]"""
import sys, os, json, time, threading, numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
FRAME, NRAY, NSUP, NINT, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
thrs = [float(t) for t in sys.argv[6].split(',')]; OUTP = sys.argv[7] if len(sys.argv) > 7 else None
r = 1 / 3; R = np.sqrt(r); rng = np.random.default_rng(seed)
ang = np.radians([0, 120, 240]); P = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros(3), np.zeros(3)]
cuts = [(np.array([0, 0, 1.0, 0]), 0.5), (np.array([0, 0, -1.0, 0]), 0.5), (np.array([0, 0, 0, 1.0]), 0.5)] if FRAME else []
def smax(d):
    s = np.full(len(d), R)
    for p in P:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - r))
    for n, c in cuts:
        dn = d @ n; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
    return s
def unit(N): d = rng.normal(size=(N, 4)); return d / np.linalg.norm(d, axis=1, keepdims=True)
def feas(x): return np.r_[r - x @ x, 1 - np.sum((P - x) ** 2, 1), [c - n @ x for n, c in cuts]]
d = unit(NRAY); S = [d * smax(d)[:, None] * (1 - 1e-12)]
sup = []
for k in range(NSUP):
    u = rng.normal(size=4); u /= np.linalg.norm(u)
    res = minimize(lambda x: -u @ x, np.zeros(4), jac=lambda x: -u, constraints=[{'type': 'ineq', 'fun': feas}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    if np.min(feas(res.x)) > -1e-10: sup.append(res.x)
if sup: S.append(np.array(sup))
d = unit(4 * NINT); sm = smax(d); ok = sm > 0.40; d, sm = d[ok][:NINT], sm[ok][:NINT]
t = rng.uniform(0.40 / sm, 1.0); S.append(d * (t * sm)[:, None])
S = np.vstack(S); M = len(S); S = np.r_[P, S]; M += 3
info = {'r': r, 'frame': FRAME, 'nsamples': int(M), 'seed': seed, 'band': True}
def band_edges(X, T):
    G = X @ X.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
    iu = np.triu_indices(len(X), 1); m = (D2[iu] >= T * T) & (D2[iu] <= 1 + 1e-12)
    return iu[0][m], iu[1][m]
def colour(n, U, V, tl):
    s = Cadical153(); var = lambda a, c: int(a) * 5 + c + 1
    for a in range(n): s.add_clause([var(a, c) for c in range(5)])
    for a, b in zip(U, V):
        for c in range(5): s.add_clause([-var(a, c), -var(b, c)])
    for k in range(3): s.add_clause([var(k, k)])   # the contacts are the first three points
    timer = threading.Timer(tl, lambda: s.interrupt()); timer.start()
    ok = s.solve_limited(expect_interrupt=True); timer.cancel()
    if ok is None: return 'TIME', None
    if not ok: return 'UNSAT', None
    m = set(l for l in s.get_model() if l > 0)
    return 'SAT', np.array([next(c for c in range(5) if var(a, c) in m) for a in range(n)])
def cegar(T, TL=float(os.environ.get('CEGAR_TL', '7200')), B=int(os.environ.get('CEGAR_B', '200'))):
    t0 = time.time(); Y = [0, 1, 2] + list(3 + rng.choice(M - 3, min(400, M - 3), replace=False))
    while time.time() - t0 < TL:
        X = S[Y]; U, V = band_edges(X, T)
        st, col = colour(len(X), U, V, max(60, TL - (time.time() - t0)))
        if st != 'SAT': return st, len(X), X
        fail = []; Yset = set(int(q) for q in Y); Zarr = np.array(X); zarr = np.array(col)
        for i in rng.permutation(M):
            if int(i) in Yset: continue
            d2 = np.sum((Zarr - S[i]) ** 2, 1); bad = set(zarr[(d2 >= T * T) & (d2 <= 1 + 1e-12)].tolist())
            okc = [c for c in range(5) if c not in bad]
            if okc: Zarr = np.vstack([Zarr, S[i]]); zarr = np.r_[zarr, okc[0]]
            else: fail.append(i)
        print(json.dumps({'T': T, 'work': len(Y), 'fail': len(fail), 'sec': round(time.time() - t0)}), flush=True)
        if not fail:
            if OUTP: np.save('%s_bandcol_%s.npy' % (OUTP, T), np.c_[Zarr, zarr])
            return 'COL', len(X), X
        Y.extend(int(q) for q in fail[:B])
    return 'TIME', len(Y), S[Y]
for T in thrs:
    st, n, X = cegar(T)
    print(json.dumps(dict(info, T=T, res=st, n=n)), flush=True)
    if st in ('UNSAT', 'TIME') and OUTP: np.save('%s_band%s_%s.npy' % (OUTP, st.lower(), T), X)
