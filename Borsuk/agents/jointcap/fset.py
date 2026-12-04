"""fset.py — the exact first-order feasible set of Theorem L's conditioning (NUMERICAL, SLSQP):
  F(r) = { w in R^4 : some completion-compatible configuration has m_K(d_sigma) = w }  (cell frame, d = d_sigma)
       = { w : exists a balanced unit chord (x,y) of C0 ∩ B(0,R) with x, y in L_w = B(w + d/2, 1) ∩ B(w - d/2, 1) }.
(The d-chord (w + d/2, w - d/2) and (x,y) are mutually compatible iff the four cross distances are <= 1.)
member(w, r) returns max |x-y|^2 over pairs in C0 ∩ B(0,R) ∩ L_w with sigma admissible; w ∈ F iff this is >= 1."""
import numpy as np
from scipy.optimize import minimize
from jc import A, DSIG, M0, X0, Y0, SIG

D = DSIG


def _cons(w, r):
    c = [{"type": "ineq", "fun": lambda z: r - np.sum((A @ z[:4]) ** 2)},
         {"type": "ineq", "fun": lambda z: r - np.sum((A @ z[4:]) ** 2)},
         {"type": "ineq", "fun": lambda z: SIG * (z[:4] - z[4:])}]
    for sgn in (1.0, -1.0):
        cen = w + sgn * D / 2
        c.append({"type": "ineq", "fun": lambda z, cen=cen: 1 - np.sum((A @ z[:4] - cen) ** 2)})
        c.append({"type": "ineq", "fun": lambda z, cen=cen: 1 - np.sum((A @ z[4:] - cen) ** 2)})
    return c


Z00 = np.concatenate([np.linalg.solve(A, X0), np.linalg.solve(A, Y0)])


def member(w, r, starts=4, z_init=None, rng=np.random.default_rng(5)):
    cons = _cons(w, r)
    best, bz = -1.0, None
    inits = [] if z_init is None else [z_init]
    inits += [np.clip(Z00 + rng.normal(0, 0.02 + 0.05 * k, 8), 0, 1) for k in range(starts)]
    for z0 in inits:
        res = minimize(lambda z: -np.sum((A @ (z[:4] - z[4:])) ** 2), z0, method="SLSQP", bounds=[(0, 1)] * 8,
                       constraints=cons, options={"maxiter": 300, "ftol": 1e-12})
        z = res.x
        x, y = A @ z[:4], A @ z[4:]
        feas = (max(x @ x, y @ y) <= r + 1e-10 and np.min(SIG * (z[:4] - z[4:])) >= -1e-10 and np.min(z) >= -1e-10
                and all(np.sum((p - w - s * D / 2) ** 2) <= 1 + 1e-10 for p in (x, y) for s in (1, -1)))
        if feas:
            v = np.sum((x - y) ** 2)
            if v > best:
                best, bz = v, z
        if best >= 1.0:
            break
    return best, bz

