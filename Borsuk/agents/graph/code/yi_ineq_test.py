#!/usr/bin/env python3
"""Test of Yi's conjectured inequality (Zenodo 23645265, Conj. 1.7): every 4-diametral configuration of diameter 1 satisfies
sum_{i != j} (1 - |x_i - x_j|^2)^2 <= 2N.  Generate many 4-diametral configurations (distinct points, KD_SEP repulsion) with
kdiam_search2's optimiser for N <= 3(d+1) and report the maximum ratio sum/N (conjecture: <= 2).
Usage: yi_ineq_test.py d N TRIALS SEED SEP"""
import sys, os, json, itertools, numpy as np
d, N, TR, seed, SEP = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
from scipy.optimize import minimize
rng = np.random.default_rng(seed); k = 4
Pp = np.array(list(itertools.combinations(range(N), 2))); pid = -np.ones((N, N), int)
for q, (a, b) in enumerate(Pp.tolist()): pid[a, b] = pid[b, a] = q
S = np.array(list(itertools.combinations(range(N), k)))
SP = np.stack([pid[S[:, a], S[:, b]] for a, b in itertools.combinations(range(k), 2)], 1)
def make_f(beta):
    def f(z):
        X = z.reshape(N, d); D = X[Pp[:, 0]] - X[Pp[:, 1]]; s = (D * D).sum(1)
        e = (1 - s) ** 2; E = e[SP]; m = E.min(1, keepdims=True); w = np.exp(-beta * (E - m)); w /= w.sum(1, keepdims=True)
        val = (w * E).sum(); ex = np.maximum(s - 1, 0); val += 10 * (ex * ex).sum(); rp = np.maximum(SEP * SEP - s, 0); val += 1000 * (rp * rp).sum()
        gE = np.bincount(SP.ravel(), weights=w.ravel(), minlength=len(Pp)); gs = gE * (-2) * (1 - s) + 20 * ex - 2000 * rp
        G = (2 * gs)[:, None] * D; g = np.zeros_like(X); np.add.at(g, Pp[:, 0], G); np.add.at(g, Pp[:, 1], -G)
        return val, g.ravel()
    return f
best_ratio = 0; found = 0; ex_best = None
for t in range(TR):
    z = rng.normal(size=N * d) * rng.uniform(0.25, 0.5)
    for beta in (5, 20, 80, 300, 1200):
        z = minimize(make_f(beta), z, jac=True, method='L-BFGS-B', options={'maxiter': 4000, 'gtol': 1e-13, 'ftol': 1e-16}).x
    X = z.reshape(N, d); Dm = ((X[:, None] - X[None]) ** 2).sum(-1); X = X / np.sqrt(Dm.max()); Dm = Dm / Dm.max()
    unit = np.abs(Dm - 1) < 1e-6
    if not unit[S[:, :, None], S[:, None, :]].any(axis=(1, 2)).all(): continue
    found += 1; M = 1 - Dm; np.fill_diagonal(M, 0)
    ratio = float((M ** 2).sum() / N)
    if ratio > best_ratio: best_ratio = ratio; ex_best = {'min_dist': float(np.sqrt(np.min(Dm + 9 * np.eye(N)))), 'units': int(unit.sum() // 2)}
print(json.dumps({'d': d, 'N': N, 'sep': SEP, 'trials': TR, 'found_4diametral': found, 'max_sum_over_N': round(best_ratio, 5), 'example': ex_best}))
