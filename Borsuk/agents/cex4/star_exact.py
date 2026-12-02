#!/usr/bin/env python3
"""cex4: E_1 of the COMPACT contact star X_0 = {p0} ∪ Sigma_0 (Sigma_0 = circumsphere points at distance 1 from p0, a 2-sphere of
angular radius 60 deg around c = -p0^) for Haar-random central simplex fans, by exact per-rotation geometric tests:
 (a) pole part: the closed cell containing p0^ contains a direction at angle >= 120 deg from p0^  <=>  min over the cell of
     <x^, p0^> <= -1/2  (min of a linear form over a simplicial cone: NNLS projection of -p0^ onto the cone);
 (b) internal part: some closed cell contains an antipodal pair (y, y*) of Sigma_0: y = cos60 c + sin60 e, y* = cos60 c - sin60 e
     (e unit, e ⊥ c).  With w_j = u_k - u_j: both in cell k  <=>  cos60 <c, w_j> >= sin60 |<e, w_j>| for all j  =>  c in cell k
     and the symmetric polytope {e in c^perp : |<e, w_j>| <= cot60 <c, w_j>} (4 slabs in R^3) reaches the unit sphere: max |e|
     over its vertices >= 1.
 (c) other diametral pairs of X_0 are (p0, y) only.  E_1 = P(a) + P(b) (different cells: p0^ and c are antipodal).
Usage: star_exact.py N SEED"""
import sys, itertools, numpy as np
def _haar4(rng):
    """Haar-distributed 4x4 orthogonal matrix (QR of a Gaussian with the sign correction of diag(R))."""
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))

from scipy.optimize import nnls
N, SEED = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(SEED)
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
p = np.array([0.0, 1.0, 0.0, 0.0]); c = -p                       # unit directions; any fixed p works by Haar invariance
B = np.linalg.svd(c[None])[2][1:]                                 # orthonormal basis of c^perp (3 x 4)
cot60 = 1 / np.sqrt(3)
def min_over_cell(G, d):
    """min of <x, d> over unit x in cone(G rows)."""
    coef, res = nnls(G.T, -d)                                      # projection of -d onto the cone
    proj = G.T @ coef
    if np.linalg.norm(proj) > 1e-12: return -np.linalg.norm(proj)
    return min((G @ d) / np.linalg.norm(G, axis=1))               # -d in the polar cone: min at a generator
def slab_reaches_sphere(Wp, t):
    """Wp: (4, 3) normals in c^perp coordinates, t: (4,) >= 0 bounds.  Polytope {e : |<e, w>| <= t}.  max |e| >= 1 ?"""
    planes = [(s * Wp[j], t[j]) for j in range(4) for s in (1, -1)]
    best = 0.0
    for a, b, cc in itertools.combinations(range(8), 3):
        A = np.array([planes[a][0], planes[b][0], planes[cc][0]]); rhs = np.array([planes[a][1], planes[b][1], planes[cc][1]])
        if abs(np.linalg.det(A)) < 1e-12: continue
        e = np.linalg.solve(A, rhs)
        if (np.abs(Wp @ e) <= t + 1e-12).all(): best = max(best, np.linalg.norm(e))
    return best >= 1 - 1e-12
cnt_a = cnt_b = 0
for _ in range(N):
    Q = _haar4(rng); U = V5 @ Q.T
    kp = int(np.argmax(U @ p)); G = -np.delete(U, kp, 0)          # generators of p's cell: -u_j, j != k
    cnt_a += min_over_cell(G, p) <= -0.5 + 1e-12
    kc = int(np.argmax(U @ c)); W = U[kc] - np.delete(U, kc, 0)  # rows w_j
    t = cot60 * (W @ c); Wp = W @ B.T
    cnt_b += slab_reaches_sphere(Wp, t)
print('N=%d  P(pole part)=%.4f  P(internal part)=%.4f  E_1(star)=%.4f  (+- %.4f)' % (N, cnt_a / N, cnt_b / N, (cnt_a + cnt_b) / N, np.sqrt((cnt_a + cnt_b) / N / N)))
