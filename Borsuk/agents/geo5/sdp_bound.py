"""sdp_bound.py (agent geo5): dimension-free (Gram) relaxation of a list-colour constraint system at threshold T.
Gram matrix G of (p_0..p_4, x_1..x_k) PSD, rho = r in [R1, R2], G_aa = rho (contacts), G_vv <= rho (points), balance
|sum_a lam0_a G_aj| <= R2 * sum_a delta_a (lam in the box lam0 +- delta; delta = 0: equality), all squared distances <= 1,
contacts of different clusters >= 1/2 apart, edges / far relations >= T^2 + t.  Returns max t (cvxpy + Clarabel).
For fixed (lam, r) the SDP is exactly the any-dimension version of the realisability problem (all constraints are linear in G);
the rank <= 4 condition is the only one dropped."""
import numpy as np
import cvxpy as cp


def sdp_max_t(rec, T, lam0, delta, R1, R2, clusters=None, solver='CLARABEL', fix_t=None, verbose=False):
    k = rec['k']; n = 5 + k; T2 = T * T
    if clusters is None: clusters = [[a] for a in range(5)]
    cl_of = {a: i for i, c in enumerate(clusters) for a in c}; rep = [c[0] for c in clusters]
    G = cp.Variable((n, n), symmetric=True); rho = cp.Variable(); t = cp.Variable()
    d2 = lambda u, w: G[u, u] + G[w, w] - 2 * G[u, w]
    cons = [G >> 0, rho >= R1, rho <= R2]
    cons += [G[a, a] == rho for a in range(5)]
    cons += [G[v, v] <= rho for v in range(5, n)]
    lam0 = np.asarray(lam0, float); eps = R2 * float(np.sum(delta))
    bal = lam0 @ G[0:5, :]
    if eps == 0: cons.append(bal == 0)
    else: cons += [bal <= eps, bal >= -eps]
    for u in range(n):
        for w in range(u + 1, n):
            cons.append(d2(u, w) <= 1)
    for a in range(5):
        for b in range(a + 1, 5):
            if cl_of[a] != cl_of[b]: cons.append(d2(a, b) >= 0.25)
            else: cons.append(d2(a, b) <= T2)
    tt = t if fix_t is None else fix_t
    for i, j in rec['edges']: cons.append(d2(5 + i, 5 + j) >= T2 + tt)
    for i in range(k):
        for a in rec['F'][i]: cons.append(d2(5 + i, rep[a]) >= T2 + tt)
    if fix_t is None:
        cons.append(t <= 1)
        prob = cp.Problem(cp.Maximize(t), cons)
    else:
        prob = cp.Problem(cp.Minimize(0), cons)
    try:
        prob.solve(solver=solver, verbose=verbose)
    except cp.error.SolverError:
        return ('solver_error', None, None, None)
    if fix_t is None: return (prob.status, None if t.value is None else float(t.value), G.value, rho.value)
    return (prob.status, None, G.value, rho.value)

