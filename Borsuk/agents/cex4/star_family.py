#!/usr/bin/env python3
"""cex4: E_1 along the Open3 row of the EXACT compact family
    X_0(r) = {p, q, r} ∪ S_p(r) ∪ dCap(-p^, theta_r/2),   R^2 = r, theta_r = 2 arcsin(1/(2 sqrt r)) (diametral central angle),
p, q, r equilateral on a great circle of the circumsphere; S_p(r) = circumsphere points at angle theta_r from p (a 2-sphere of angular
radius 180 - theta_r about -p^); dCap(-p^, theta_r/2) = circumsphere points at angle theta_r/2 from -p^ (2-sphere, antipodal pairs at
theta_r).  Admissible for theta_r >= 120 deg (all cross angles <= theta_r; checked in the note); at r = 1/3 both spheres coincide (the
contact star).  Diametral pairs: (p, S_p(r)) and the antipodal pairs of dCap; none else for r < 1/3.  Hence, for a Haar central fan,
E_1 = q*(theta_r) + s*(theta_r),  q*(t) = P(cell of a random u reaches angle >= t from u),  s*(t) = P(cell of a random c contains
c cos(t/2) +- e sin(t/2) for some unit e ⊥ c)  <=>  max |e| over {e ⊥ c : |<e, w_j>| <= <c, w_j>} >= tan(t/2)  (w_j = u_k - u_j).
Fixed closed-form fan, uniform random u (Haar-equivalent).  Usage: star_family.py N SEED"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, itertools, numpy as np
from scipy.optimize import nnls
N, SEED = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(SEED)
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
def min_over_cell(G, d):
    coef, res = nnls(G.T, -d); proj = G.T @ coef
    if np.linalg.norm(proj) > 1e-12: return -np.linalg.norm(proj)
    return min((G @ d) / np.linalg.norm(G, axis=1))
def slab_max(Wp, t):
    planes = [(s * Wp[j], t[j]) for j in range(4) for s in (1, -1)]; best = 0.0
    for a, b, cc in itertools.combinations(range(8), 3):
        A = np.array([planes[a][0], planes[b][0], planes[cc][0]]); rhs = np.array([planes[a][1], planes[b][1], planes[cc][1]])
        if abs(np.linalg.det(A)) < 1e-12: continue
        e = np.linalg.solve(A, rhs)
        if (np.abs(Wp @ e) <= t * (1 + 1e-9) + 1e-12).all(): best = max(best, np.linalg.norm(e))
    return best
ecc = np.empty(N); M = np.empty(N)
for i in range(N):
    u = rng.normal(size=4); u /= np.linalg.norm(u)
    k = int(np.argmax(V5 @ u)); ecc[i] = np.degrees(np.arccos(np.clip(min_over_cell(-np.delete(V5, k, 0), u), -1, 1)))
    c = -u; kc = int(np.argmax(V5 @ c)); W = V5[kc] - np.delete(V5, kc, 0)
    B = np.linalg.svd(c[None])[2][1:]; M[i] = slab_max(W @ B.T, W @ c)
np.save((_paths_os.path.join(_paths_tmp(), 'bc/star_family_%d.npy')) % SEED, np.c_[ecc, M])
print('N', N, 'max ecc %.3f deg (cell diameter 131.810)' % ecc.max())
for r in [0.3, 0.305, 0.31, 0.315, 0.32, 0.325, 0.33, 1 / 3]:
    th = 2 * np.degrees(np.arcsin(1 / (2 * np.sqrt(r)))); q = (ecc >= th - 1e-9).mean(); s = (M >= np.tan(np.radians(th / 2)) * (1 - 1e-12)).mean()
    print('r %.4f theta %.3f  q* %.4f  s* %.4f  E_1(X_0(r)) %.4f +- %.4f' % (r, th, q, s, q + s, np.sqrt((q + s) / N)))
