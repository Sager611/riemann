"""fset_vf.py — first-order feasible set for the VERTEX-FACET family (agent jointcap; capture2's Lemma V / Theorem V setting).
VF rigid chord (vertex 1): x_v = rho*w_1, y_v = rho*sqrt(2/3)*(w_2+w_3+w_4), rho^2 = r_vf = (4 - sqrt 6)/5; d_v = x_v - y_v (unit),
m_v = (x_v + y_v)/2, |m_v|^2 = r_vf - 1/4.  F_vf(r) = { w : exists a unit chord (x,y) of C0 ∩ B(0,R) with sigma1 = (+,-,-,-)
admissible (either orientation) and x, y in L_w = B(w + d_v/2, 1) ∩ B(w - d_v/2, 1) }.
member_vf(w, r) returns max |x-y|^2 over such pairs (w ∈ F_vf iff >= 1)."""
import numpy as np
from scipy.optimize import minimize
from jc import A

RVF = (4 - np.sqrt(6)) / 5
RHO = np.sqrt(RVF)
XV = RHO * A[:, 0]
YV = RHO * np.sqrt(2 / 3) * (A[:, 1] + A[:, 2] + A[:, 3])
DV = XV - YV
MV = (XV + YV) / 2
SIG1 = np.array([1.0, -1, -1, -1])
ZV = np.concatenate([np.linalg.solve(A, XV), np.linalg.solve(A, YV)])


def _cons(w, r):
    c = [{"type": "ineq", "fun": lambda z: r - np.sum((A @ z[:4]) ** 2)},
         {"type": "ineq", "fun": lambda z: r - np.sum((A @ z[4:]) ** 2)},
         {"type": "ineq", "fun": lambda z: SIG1 * (z[:4] - z[4:])}]
    for sgn in (1.0, -1.0):
        cen = w + sgn * DV / 2
        c.append({"type": "ineq", "fun": lambda z, cen=cen: 1 - np.sum((A @ z[:4] - cen) ** 2)})
        c.append({"type": "ineq", "fun": lambda z, cen=cen: 1 - np.sum((A @ z[4:] - cen) ** 2)})
    return c


def member_vf(w, r, starts=4, z_init=None, rng=np.random.default_rng(9)):
    cons = _cons(w, r)
    best, bz = -1.0, None
    inits = [] if z_init is None else [z_init]
    inits += [np.clip(ZV + rng.normal(0, 0.01 + 0.03 * k, 8), 0, 1) for k in range(starts)]
    for z0 in inits:
        res = minimize(lambda z: -np.sum((A @ (z[:4] - z[4:])) ** 2), z0, method="SLSQP", bounds=[(0, 1)] * 8,
                       constraints=cons, options={"maxiter": 300, "ftol": 1e-12})
        z = res.x
        x, y = A @ z[:4], A @ z[4:]
        feas = (max(x @ x, y @ y) <= r + 1e-10 and np.min(SIG1 * (z[:4] - z[4:])) >= -1e-10 and np.min(z) >= -1e-10
                and all(np.sum((p - w - s * DV / 2) ** 2) <= 1 + 1e-10 for p in (x, y) for s in (1, -1)))
        if feas:
            v = np.sum((x - y) ** 2)
            if v > best:
                best, bz = v, z
        if best >= 1.0:
            break
    return best, bz

