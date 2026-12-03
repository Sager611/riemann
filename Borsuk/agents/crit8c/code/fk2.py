#!/usr/bin/env python3
"""Lean, time-limited k-diametral search (agent crit8c; same problem as fk.py and graph/code/kdiam_search2.py):
n points in R^d, all squared distances s <= 1, every (k+1)-subset Q contains a pair with s = 1 (alpha <= k, chi >= n/k).
Penalty = sum_pairs max(s-1,0)^2 + sum_Q max(1 - max_{pairs in Q} s, 0)^2 [+ sum_pairs max(SEP^2 - s, 0)^2 if SEP > 0].
Usage: fk2.py n d k TL_SECONDS SEED MODE(rand|simp) SEP OUTPREFIX
Writes OUTPREFIX.json (summary, all start values) and OUTPREFIX.npy (best configuration)."""
import sys, json, time, itertools, numpy as np
from scipy.optimize import minimize
n, d, k = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); TL = float(sys.argv[4]); seed = int(sys.argv[5])
mode, SEP, OUT = sys.argv[6], float(sys.argv[7]), sys.argv[8]
iu, ju = np.triu_indices(n, 1); P = len(iu)
pid = np.zeros((n, n), np.int16); pid[iu, ju] = np.arange(P); pid[ju, iu] = np.arange(P)
Q = np.array(list(itertools.combinations(range(n), k + 1)), dtype=np.uint8)
PQ = np.stack([pid[Q[:, a], Q[:, b]] for a, b in itertools.combinations(range(k + 1), 2)], 1)
del Q
nQ = PQ.shape[0]; rows = np.arange(nQ)
rng = np.random.default_rng(seed)
def f(z):
    X = z.reshape(n, d); D = X[iu] - X[ju]; s = np.einsum('ij,ij->i', D, D)
    over = np.maximum(s - 1.0, 0.0); val = float(over @ over); gs = 2.0 * over
    SQ = s[PQ]; am = np.argmax(SQ, 1); r = np.maximum(1.0 - SQ[rows, am], 0.0); del SQ
    val += float(r @ r); gs -= np.bincount(PQ[rows, am], weights=2.0 * r, minlength=P)
    if SEP > 0:
        w = np.maximum(SEP * SEP - s, 0.0); val += float(w @ w); gs -= 2.0 * w
    G = (2.0 * gs)[:, None] * D; gX = np.zeros_like(X); np.add.at(gX, iu, G); np.add.at(gX, ju, -G)
    return val, gX.ravel()
def x0():
    if mode == 'simp':
        V = np.eye(d + 1) - 1.0 / (d + 1); B = np.linalg.qr(np.vstack([np.ones(d + 1), np.eye(d + 1)[:-1]]).T)[0][:, 1:]
        S = (V @ B) / np.sqrt(2.0); pts = S[np.arange(n) % (d + 1)]
        return (pts + 0.05 * rng.normal(size=pts.shape)).ravel()
    return (rng.normal(size=(n, d)) * 0.33).ravel()
t0 = time.time(); vals = []; best = (np.inf, None)
while time.time() - t0 < TL:
    r = minimize(f, x0(), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-15})
    if not np.isfinite(r.fun): continue
    vals.append(float(r.fun))
    if r.fun < best[0]:
        best = (float(r.fun), r.x.copy()); np.save(OUT + '.npy', best[1].reshape(n, d))
    if best[0] < 1e-24: break
X = best[1].reshape(n, d); D = X[iu] - X[ju]; s = np.einsum('ij,ij->i', D, D)
json.dump({'n': n, 'd': d, 'k': k, 'mode': mode, 'sep': SEP, 'seed': seed, 'starts': len(vals), 'best': best[0],
           'sorted_vals_head': sorted(vals)[:20], 'max_s': float(s.max()), 'min_s': float(s.min()),
           'sec': round(time.time() - t0, 1)}, open(OUT + '.json', 'w'))
print(json.dumps({'n': n, 'd': d, 'k': k, 'mode': mode, 'sep': SEP, 'starts': len(vals), 'best': best[0], 'sec': round(time.time() - t0, 1)}))
