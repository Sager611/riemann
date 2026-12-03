"""bandpool.py (agent sep4): hard point pools for the SEP4 pool CEGAR, any four-contact configuration (conf/*.json).
Sampling as crux3/band4.py: NRAY points of the boundary of Omega4 along random rays, NSUP support points, NINT interior points with
|x| >= SHELL.  Then crux3's band CEGAR (pysat instead of kissat): find a subset whose band graph {T_band <= |x - y| <= 1} is not
5-colourable (a fixed-rule obstruction, like B95 at the regular configuration) and save it; if a fixed colouring of the whole sample
exists (no obstruction), save the whole sample.  Points are scaled strictly inside the circumsphere (factor 1 - 1e-7).
Usage: bandpool.py CONF.json T_band NRAY NSUP NINT SEED OUT.npy [TL_sec]"""
import sys, os, json, time
import numpy as np
from scipy.optimize import minimize
from pysat.solvers import Cadical153
CONF, TB, NRAY, NSUP, NINT, seed, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
TL = float(sys.argv[8]) if len(sys.argv) > 8 else 1800
J = json.load(open(CONF)); P = np.array(J['P'], float)[:4]; r = float(J['r']); R = np.sqrt(r)
rng = np.random.default_rng(seed); SHELL = float(os.environ.get('SHELL_R', '0.39'))


def smax(d):
    s = np.full(len(d), R)
    for p in P:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(np.maximum(dp * dp + 1 - p @ p, 0)))
    return s


def unit(N):
    d = rng.normal(size=(N, 4)); return d / np.linalg.norm(d, axis=1, keepdims=True)


def feas(x):
    return np.r_[r - x @ x, 1 - np.sum((P - x) ** 2, 1)]


d = unit(NRAY); S = [d * smax(d)[:, None] * (1 - 1e-12)]
sup = []
for k in range(NSUP):
    u = rng.normal(size=4); u /= np.linalg.norm(u)
    res = minimize(lambda x: -u @ x, np.zeros(4), jac=lambda x: -u, constraints=[{'type': 'ineq', 'fun': feas}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    if np.min(feas(res.x)) > -1e-10:
        sup.append(res.x * (1 - 1e-12))
if sup:
    S.append(np.array(sup))
if NINT:
    d = unit(4 * NINT); sm = smax(d); ok = sm > SHELL; d, sm = d[ok][:NINT], sm[ok][:NINT]
    u = rng.uniform(0, 1, len(d)); s = (SHELL ** 4 + u * (sm ** 4 - SHELL ** 4)) ** 0.25
    S.append(d * s[:, None])
S = np.vstack(S)
S = S * np.minimum(1.0, np.sqrt((r - 1e-7) / np.maximum((S * S).sum(1), 1e-30)))[:, None]
S = S[(((S[:, None, :] - P[None]) ** 2).sum(2) <= 1 - 1e-12).all(1)]
M = len(S)


def band_edges(X, T):
    nn = np.sum(X * X, 1); D2 = nn[:, None] + nn[None] - 2 * X @ X.T
    iu = np.triu_indices(len(X), 1); v = D2[iu]; m = (v >= T * T) & (v <= 1.0)
    return iu[0][m], iu[1][m]


def colour(n, U, V):
    s = Cadical153(); var = lambda a, c: 5 * int(a) + c + 1
    for a in range(n):
        s.add_clause([var(a, c) for c in range(5)])
    for a, b in zip(U.tolist(), V.tolist()):
        for c in range(5):
            s.add_clause([-var(a, c), -var(b, c)])
    if len(U):
        s.add_clause([var(U[0], 0)]); s.add_clause([var(V[0], 1)])
    if not s.solve():
        s.delete(); return None
    lits = set(v for v in s.get_model() if v > 0); s.delete()
    return np.array([next(c for c in range(5) if var(a, c) in lits) for a in range(n)])


t0 = time.time(); Y = list(rng.choice(M, min(400, M), replace=False)); rnd = 0; res = 'TIME'
while time.time() - t0 < TL:
    X = S[Y]; U, V = band_edges(X, TB); rnd += 1
    col = colour(len(X), U, V)
    if col is None:
        res = 'UNSAT'; break
    fail = []; Yset = set(int(q) for q in Y); Zarr = np.array(X); zarr = np.array(col)
    for i in rng.permutation(M):
        if int(i) in Yset:
            continue
        d2 = np.sum((Zarr - S[i]) ** 2, 1); bad = set(zarr[(d2 >= TB * TB) & (d2 <= 1.0)].tolist())
        okc = [c for c in range(5) if c not in bad]
        if okc:
            Zarr = np.vstack([Zarr, S[i]]); zarr = np.r_[zarr, okc[0]]
        else:
            fail.append(int(i))
    print(json.dumps({'T': TB, 'round': rnd, 'n': len(Y), 'fail': len(fail), 'sec': round(time.time() - t0)}), flush=True)
    if not fail:
        res = 'COL'; break
    Y.extend(fail[:200])
X = S[Y] if res == 'UNSAT' else S
np.save(OUT, X)
print(json.dumps({'conf': CONF, 'T_band': TB, 'samples': M, 'result': res, 'pool': len(X), 'sec': round(time.time() - t0)}), flush=True)
