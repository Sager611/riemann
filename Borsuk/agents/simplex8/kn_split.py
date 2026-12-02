#!/usr/bin/env python3
"""simplex8: K_n in R^n, straddling case.  V = regular (n-1)-simplex (edge 1) in H = {s = 0}, apex a+ = (0, h).
Rule: top part X ∩ {s >= 0} uses the Voronoi cells of Δ+ = V ∪ {a+} (Theorem B), bottom X ∩ {-sig <= s <= 0} uses the
Voronoi cells of V (same label j).  Compute (numerically, multistart SLSQP):
 (ii)  max |y - y'| for y, y' in Vor_j(V) ∩ W ∩ {-sig <= s <= 0}
 (iii) max |x - y|  for x in C_j(Δ+) ∩ W ∩ {s >= 0} (cell of v_j in Δ+), y in Vor_j(V) ∩ W ∩ {-sig <= s <= 0}.
Usage: kn_split.py n sig starts seed"""
import sys, json, math, numpy as np
from scipy.optimize import minimize
n, sig, NS, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(seed)
E = np.eye(n) - 1.0 / n; U, s_, Vt = np.linalg.svd(E); B = U[:, :n - 1] * s_[:n - 1]; B /= np.linalg.norm(B[0] - B[1])
V = np.c_[B, np.zeros(n)]; h = math.sqrt(1 - (V[0] ** 2).sum()); ap = np.r_[np.zeros(n - 1), h]
Dp = np.r_[V, [ap]]
def blk(z, i): return z[i * n:(i + 1) * n]
def W(i): return {'type': 'ineq', 'fun': lambda z, i=i: 1 - ((blk(z, i) - V) ** 2).sum(1)}
def vorV(i): return {'type': 'ineq', 'fun': lambda z, i=i: ((blk(z, i) - V[1:]) ** 2).sum(1) - ((blk(z, i) - V[0]) ** 2).sum()}
def vorDp(i): return {'type': 'ineq', 'fun': lambda z, i=i: ((blk(z, i) - Dp[1:]) ** 2).sum(1) - ((blk(z, i) - Dp[0]) ** 2).sum()}
def below(i): return {'type': 'ineq', 'fun': lambda z, i=i: np.array([-blk(z, i)[-1], blk(z, i)[-1] + sig])}
def above(i): return {'type': 'ineq', 'fun': lambda z, i=i: np.atleast_1d(blk(z, i)[-1])}
def run(cons, init):
    best = 0
    for st in range(NS):
        r = minimize(lambda z: -((blk(z, 0) - blk(z, 1)) ** 2).sum(), init(), constraints=cons, method='SLSQP', options={'maxiter': 2000, 'ftol': 1e-14})
        if all(np.min(np.atleast_1d(c['fun'](r.x))) >= -1e-9 for c in cons): best = max(best, -r.fun)
    return math.sqrt(best)
ii = run([W(0), W(1), vorV(0), vorV(1), below(0), below(1)], lambda: np.r_[V[0] * rng.uniform(0, 1) + rng.normal(size=n) * 0.2, V[0] * rng.uniform(-0.5, 1) + rng.normal(size=n) * 0.2])
iii = run([W(0), W(1), vorDp(0), above(0), vorV(1), below(1)], lambda: np.r_[V[0] * rng.uniform(0, 1) + rng.normal(size=n) * 0.2, V[0] * rng.uniform(-0.5, 1) + rng.normal(size=n) * 0.2])
def witness(i, j):   # z = block 2 : W, height >= depth of y (block 1), within 1 of x (block 0) and y
    return [W(2), {'type': 'ineq', 'fun': lambda z: np.array([blk(z, 2)[-1] + blk(z, 1)[-1], 1 - ((blk(z, 2) - blk(z, 0)) ** 2).sum(), 1 - ((blk(z, 2) - blk(z, 1)) ** 2).sum()])}]
iii_w = run([W(0), W(1), vorDp(0), above(0), vorV(1), below(1)] + witness(0, 1),
            lambda: np.r_[V[0] * rng.uniform(0, 1) + rng.normal(size=n) * 0.2, V[0] * rng.uniform(-0.5, 1) + rng.normal(size=n) * 0.2, ap * rng.uniform(0, 0.7) + rng.normal(size=n) * 0.1])
print(json.dumps({'n': n, 'sig': sig, '(iii) with top witness z (s_z >= depth(y), |z-x|,|z-y| <= 1)': round(iii_w, 5)}))
print(json.dumps({'n': n, 'sig': sig, 'h': round(h, 4), '(ii) bottom Vor_j diam': round(ii, 5), '(iii) top C_j(Δ+) vs bottom Vor_j': round(iii, 5)}))
