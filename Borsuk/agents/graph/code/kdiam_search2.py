#!/usr/bin/env python3
"""k-diametral configuration search with softmin annealing (see kdiam_search.py for the problem).
N points in R^d, all distances <= 1, every k points contain a pair at distance exactly 1.  N > (k-1)(d+1) => chi >= N/(k-1) > d+1.
Each start: random init (mode 'rand') or a (k-1)-fold regular simplex plus random extra points, perturbed (mode 'simp');
beta schedule 5,20,80,300,1200 with L-BFGS at each stage.  Exact check after rescaling to diameter 1 (tol 1e-6).
Usage: kdiam_search2.py d k N STARTS SEED MODE(rand|simp|mix) [TL_seconds]"""
import sys, os, itertools, json, time, numpy as np
from scipy.optimize import minimize
d, k, N, NS, seed = map(int, sys.argv[1:6]); mode = sys.argv[6]; TL = float(sys.argv[7]) if len(sys.argv) > 7 else 1e9
rng = np.random.default_rng(seed); t0 = time.time()
SEP = float(os.environ.get('KD_SEP', '0')); WSEP = float(os.environ.get('KD_WSEP', '1000'))   # optional repulsion: pairs closer than SEP are penalised (search for distinct points)
Pp = np.array(list(itertools.combinations(range(N), 2))); pid = -np.ones((N, N), int)
for q, (a, b) in enumerate(Pp.tolist()): pid[a, b] = pid[b, a] = q
S = np.array(list(itertools.combinations(range(N), k)))
SP = np.stack([pid[S[:, a], S[:, b]] for a, b in itertools.combinations(range(k), 2)], 1)
def make_f(beta):
    def f(z):
        X = z.reshape(N, d); D = X[Pp[:, 0]] - X[Pp[:, 1]]; s = (D * D).sum(1)
        e = (1 - s) ** 2; E = e[SP]; m = E.min(1, keepdims=True); w = np.exp(-beta * (E - m)); w /= w.sum(1, keepdims=True)
        val = (w * E).sum(); ex = np.maximum(s - 1, 0); val += 10 * (ex * ex).sum()
        rp = np.maximum(SEP * SEP - s, 0); val += WSEP * (rp * rp).sum()
        gE = np.bincount(SP.ravel(), weights=w.ravel(), minlength=len(Pp)); gs = gE * (-2) * (1 - s) + 20 * ex - 2 * WSEP * rp
        G = (2 * gs)[:, None] * D; g = np.zeros_like(X); np.add.at(g, Pp[:, 0], G); np.add.at(g, Pp[:, 1], -G)
        return val, g.ravel()
    return f
def simplex(dd):
    V = np.eye(dd + 1) - 1.0 / (dd + 1); U, s_, Vt = np.linalg.svd(V); P = V @ Vt[:dd].T
    return P / np.linalg.norm(P[0] - P[1])
def init(st):
    m = mode if mode != 'mix' else ('rand' if st % 2 == 0 else 'simp')
    if m == 'rand': return rng.normal(size=(N, d)) * rng.uniform(0.25, 0.5)
    base = np.repeat(simplex(d), k - 1, axis=0)[:N]; extra = N - len(base)
    X = np.vstack([base, rng.normal(size=(extra, d)) * 0.3]) if extra > 0 else base
    return X + rng.normal(size=X.shape) * rng.uniform(0.01, 0.15)
def exact_ok(X):
    Dm = ((X[:, None] - X[None]) ** 2).sum(-1); X = X / np.sqrt(Dm.max()); Dm = Dm / Dm.max()
    unit = np.abs(Dm - 1) < 1e-6
    sep_ok = SEP == 0 or np.sqrt(np.min(Dm + 9 * np.eye(N))) >= SEP / 2
    return bool(sep_ok and unit[S[:, :, None], S[:, None, :]].any(axis=(1, 2)).all()), X, Dm
best = (np.inf, None); found = None; st = 0
for st in range(NS):
    if time.time() - t0 > TL: break
    z = init(st).ravel()
    for beta in (5, 20, 80, 300, 1200):
        r = minimize(make_f(beta), z, jac=True, method='L-BFGS-B', options={'maxiter': 4000, 'gtol': 1e-13, 'ftol': 1e-16}); z = r.x
    ok, X, Dm = exact_ok(z.reshape(N, d))
    if r.fun < best[0]: best = (r.fun, X)
    if ok: found = X; break
    if (st + 1) % 100 == 0: print(json.dumps({'progress': st + 1, 'best': float(best[0]), 'sec': round(time.time() - t0)}), file=sys.stderr, flush=True)
res = {'d': d, 'k': k, 'N': N, 'bound': (k - 1) * (d + 1), 'mode': mode, 'sep': SEP, 'seed': seed, 'starts_run': st + 1, 'best_penalty': float(best[0]), 'found': found is not None, 'sec': round(time.time() - t0, 1)}
if found is not None:
    Dm = ((found[:, None] - found[None]) ** 2).sum(-1); md = np.sqrt(np.min(Dm + 9 * np.eye(N)))
    res['min_dist'] = round(float(md), 5)
    od = os.environ.get('KD_OUTDIR', 'Borsuk/agents/graph/out'); os.makedirs(od, exist_ok=True)
    json.dump(found.tolist(), open(os.path.join(od, 'found_kdiam_d%d_k%d_N%d_s%d.json' % (d, k, N, seed)), 'w'))
print(json.dumps(res))
