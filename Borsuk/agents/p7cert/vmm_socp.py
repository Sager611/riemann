"""Fast shared-multiplier vertex method via SOCP (cvxpy + Clarabel); same model as powvert.vmm (no circumball).
For direction d and vertex set {s_v}: minimize t s.t. for all v: G_v(m+, d) + G_v(m-, -d) - |d|_{E_v} <= t,
G_v(m, d) = <w, eps_v>/2 - <nu, c_v> + Theta + t00 + w'E_v w/(4 Theta'),  w = d + nu - 2 theta, Theta' = Theta + t00.
Requires E_v positive definite (checked).  Numerical."""
import numpy as np, cvxpy as cp
def vmm_socp(Vs, d, solver='CLARABEL'):
    nv = len(Vs); m = {}
    for sg in (1, -1):
        m[sg] = (cp.Variable(4, nonneg=True), cp.Variable(4, nonneg=True), cp.Variable(nonneg=True))
    t = cp.Variable(); cons = []
    for V in Vs:
        L = np.linalg.cholesky(V.E); tot = 0
        for sg in (1, -1):
            nu, th, t00 = m[sg]; w = sg * d + nu - 2 * th; Tp = cp.sum(th) + t00
            tot = tot + w @ V.eps / 2 - nu @ V.c + cp.sum(th) + t00 + cp.quad_over_lin(L.T @ w, 4 * Tp)
        cons.append(tot - np.sqrt(d @ V.E @ d) <= t)
    for sg in (1, -1): cons.append(cp.sum(m[sg][1]) + m[sg][2] >= 1e-6)
    pr = cp.Problem(cp.Minimize(t), cons); pr.solve(solver=solver)
    return pr.value
