"""Convexity reduction test.  For fixed multipliers m the dual bound G(d; m; s) is affine in s, so
Psi_d(s; m) = G(d; m+; s) + G(-d; m-; s) - ||d||_E(s) is CONVEX in s.  The configuration domain
Omega' = {s in [0, dmax]^10 : R(1 - s) >= r0} has conv(Omega') = Delta = conv(0, dmax e_1, ..., dmax e_10) (Lemma S).
Hence P7(r0) follows if for every direction d there are multipliers m with Psi_d(s_v; m) < 0 at the 11 vertices s_v.
This script: for sampled directions, min over m of max_v Psi_d(s_v; m)/||d||_E(s_v)  (convex minimax, numerical)."""
import sys, math, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/p7cert')
from p7c import E_of_s, cell_data_s, support, Gval
r0 = float(sys.argv[1]); ND = int(sys.argv[2]); which = sys.argv[3] if len(sys.argv) > 3 else 'all'
dmax = (2 - 5 * r0) / (3 * r0 - 1)
V = [np.zeros(10)] + [dmax * np.eye(10)[k] for k in range(10)]
if which == 'one': V = [np.zeros(10), dmax * np.eye(10)[4]]
data = [cell_data_s(s) for s in V]
def psi_all(d, mp, mm):
    out = []
    for (E, M, eps, lam, r) in data:
        nu1, th1 = mp[:4], mp[4:]; nu2, th2 = mm[:4], mm[4:]
        g = Gval(d, nu1, th1, E, eps) + Gval(-d, nu2, th2, E, eps)
        out.append((g - math.sqrt(d @ E @ d)) / math.sqrt(d @ E @ d))
    return np.array(out)
def solve_dir(d):
    # start: multipliers optimal at each vertex; take the one with the best worst-case, then minimax refine
    best = None
    for (E, M, eps, lam, r) in data:
        a1, n1, t1, _ = support(M, lam, r, d, tfinal=1e9); a2, n2, t2, _ = support(M, lam, r, -d, tfinal=1e9)
        m0 = np.r_[n1, t1, n2, t2]
        v = np.max(psi_all(d, m0[:8], m0[8:]))
        if best is None or v < best[0]: best = (v, m0)
    z0 = np.r_[np.log(np.maximum(best[1], 1e-12)), best[0]]
    f = lambda z: z[-1]
    cons = [{'type': 'ineq', 'fun': lambda z: z[-1] - psi_all(d, np.exp(z[:8]), np.exp(z[8:16]))}]
    res = minimize(f, z0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-10})
    m = np.exp(res.x[:16]); val = np.max(psi_all(d, m[:8], m[8:]))
    return min(val, best[0]), best[0]
rng = np.random.default_rng(1)
dirs = []
# critical directions of each extremal vertex (vertex-pair diameter direction) + random
import itertools
SUBS = np.array(list(itertools.product((0, 1), repeat=4)), float)
for (E, M, eps, lam, r) in data:
    Qs = np.einsum('si,ij,sj->s', SUBS, M, SUBS); c = 1 - SUBS @ lam
    tau = (1 - r) / (c + np.sqrt(c * c + (1 - r) * Qs)); A = tau[:, None] * SUBS
    best = (-1, None)
    for i in range(16):
        for j in range(16):
            dd = A[i] - A[j]; v = dd @ M @ dd
            if v > best[0]: best = (v, M @ dd)
    dirs.append(best[1] / np.linalg.norm(best[1]))
for _ in range(ND): dirs.append(rng.normal(size=4))
worst = -9; worst0 = -9
for i, d in enumerate(dirs):
    v, v0 = solve_dir(d / np.linalg.norm(d))
    worst = max(worst, v); worst0 = max(worst0, v0)
    if i < len(V) or i % 20 == 0: print('dir', i, 'minimax %.4f (best single-vertex multipliers %.4f)' % (v, v0), flush=True)
print('r0', r0, 'vertices', len(V), 'directions', len(dirs), 'worst minimax value %.4f, worst single %.4f' % (worst, worst0))
