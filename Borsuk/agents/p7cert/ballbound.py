"""Numerical test of the BALL bound via the argmax decomposition (cell of p_1, x-space, o = 0):
K' = U_j K'_j, K'_j = {x in cell : a_j(x) = max_k a_k(x), |x - p_j| <= 1} (other balls implied), and on K'_j
  |x - x0|^2 <= 1 - r + |x0|^2 + 2 <x, p_j - x0>      (subtract the ball-j constraint).
So R(x0)^2 <= max_j [1 - r + |x0|^2 + 2 h_{K'_j}(p_j - x0)].  Compare with the true circumradius and the diameter."""
import sys, math, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/p7cert')
from cellgeo import pos_from_edges2, family_edges
def hKj(P, j, u, r):
    # max <u, x> s.t. <x, p_0 - p_k> >= 0 (k = 1..4), <x, p_k> <= <x, p_j> for all k (a_k <= a_j), |x - p_j|^2 <= 1
    cons = [{'type': 'ineq', 'fun': (lambda x, k=k: x @ (P[0] - P[k]))} for k in range(1, 5)]
    cons += [{'type': 'ineq', 'fun': (lambda x, k=k: x @ (P[k] - P[j]))} for k in range(1, 5) if k != j]   # a_k <= a_j <=> <x, p_0 - p_k> <= <x, p_0 - p_j> <=> <x, p_k - p_j> >= 0
    cons += [{'type': 'ineq', 'fun': (lambda x: 1 - np.sum((x - P[j]) ** 2))}]
    best = -1e9
    for x0 in [P[0] * 0.5, P[0] * 0.2 + 0.1 * P[j], np.zeros(4) + 1e-3 * P[0]]:
        res = minimize(lambda x: -(u @ x), x0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-14})
        if res.success or True:
            x = res.x
            if all(c['fun'](x) >= -1e-9 for c in cons): best = max(best, u @ x)
    return best
def farthest(P, x0, r, n=4000, seed=0):
    # sample the cell body boundary by maximising |x - x0|^2 from random starts (local), within K'
    rng = np.random.default_rng(seed)
    cons = [{'type': 'ineq', 'fun': (lambda x, k=k: x @ (P[0] - P[k]))} for k in range(1, 5)]
    cons += [{'type': 'ineq', 'fun': (lambda x, k=k: 1 - np.sum((x - P[k]) ** 2))} for k in range(5)]
    best = 0
    for _ in range(n):
        xs = P[0] * rng.uniform(0, 1) + 0.3 * rng.normal(size=4)
        res = minimize(lambda x: -np.sum((x - x0) ** 2), xs, constraints=cons, method='SLSQP', options={'maxiter': 300})
        x = res.x
        if all(c['fun'](x) >= -1e-9 for c in cons): best = max(best, np.sum((x - x0) ** 2))
    return math.sqrt(best)
for edge in [float(e) for e in sys.argv[1].split(',')]:
    P, lam, r = pos_from_edges2(family_edges(edge))
    # optimise x0 for the ball bound
    def bound(x0):
        return max(1 - r + x0 @ x0 + 2 * hKj(P, j, P[j] - x0, r) for j in range(1, 5))
    x0 = 0.35 * P[0]
    res = minimize(bound, x0, method='Nelder-Mead', options={'xatol': 1e-7, 'fatol': 1e-9, 'maxiter': 3000})
    x0 = res.x; B = bound(x0)
    Rtrue = farthest(P, x0, r, n=300)
    print('edge %.3f r %.5f: ball bound sqrt %.4f (2x = %.4f); sampled farthest from x0 %.4f; |x0| %.4f' % (edge, r, math.sqrt(max(B, 0)), 2 * math.sqrt(max(B, 0)), Rtrue, np.linalg.norm(x0)), flush=True)
