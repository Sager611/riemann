"""fset_h.py — first-order feasible set with the 1-D Hermite (great-circle ODE) condition added (agent jointcap).
For K of constant width 1 and the great circle gamma(t) = cos t d + sin t e through d = d_sigma and the chord direction u (e unit
tangent at d toward u, L = angle(d,u)), f = phi∘gamma satisfies f'' + f = k, |k| <= 1/2, with
  f(0) = <w,d>, f'(0) = <w,e>  (w = m_K(d)),  f(L) = <m,u>, f'(L) = <m, -sin L d + cos L e>  (m = chord midpoint).
Feasible iff res := (f(L) - f(0)cos L - f'(0) sin L, f'(L) + f(0) sin L - f'(0) cos L) lies in R_L = {(int_0^L sin t k, int_0^L cos t k)},
support function h(n) = 1/2 int_0^L |n1 sin t + n2 cos t| dt (checked on NDIR directions: a necessary condition => relaxation).
F_H(r) = { w : exists a balanced unit chord (x,y) of C0 ∩ B(0,R) with x, y in L_w AND the Hermite condition }."""
import numpy as np
from scipy.optimize import minimize
from jc import A, DSIG, SIG
from fset import Z00

D = DSIG
NDIR = 16
TH = np.linspace(0, 2 * np.pi, NDIR, endpoint=False)
NV = np.stack([np.cos(TH), np.sin(TH)], axis=1)
TT = np.linspace(0, 1, 41)


def supp(L):
    t = TT * L
    vals = np.abs(NV[:, 0:1] * np.sin(t)[None, :] + NV[:, 1:2] * np.cos(t)[None, :])
    return 0.5 * np.trapezoid(vals, t, axis=1)


def hermite_slack(w, z):
    x, y = A @ z[:4], A @ z[4:]
    u, m = x - y, (x + y) / 2
    u = u / np.linalg.norm(u)
    c = np.clip(u @ D, -1, 1)
    L = np.arccos(c)
    if L < 1e-6:
        return np.ones(NDIR)
    e = (u - c * D) / np.sin(L)
    f0, f0p = w @ D, w @ e
    fL, fLp = m @ u, m @ (-np.sin(L) * D + np.cos(L) * e)
    res = np.array([fL - f0 * np.cos(L) - f0p * np.sin(L), fLp + f0 * np.sin(L) - f0p * np.cos(L)])
    return supp(L) - NV @ res


def _cons(w, r):
    c = [{"type": "ineq", "fun": lambda z: r - np.sum((A @ z[:4]) ** 2)},
         {"type": "ineq", "fun": lambda z: r - np.sum((A @ z[4:]) ** 2)},
         {"type": "ineq", "fun": lambda z: SIG * (z[:4] - z[4:])},
         {"type": "ineq", "fun": lambda z: hermite_slack(w, z)}]
    for sgn in (1.0, -1.0):
        cen = w + sgn * D / 2
        c.append({"type": "ineq", "fun": lambda z, cen=cen: 1 - np.sum((A @ z[:4] - cen) ** 2)})
        c.append({"type": "ineq", "fun": lambda z, cen=cen: 1 - np.sum((A @ z[4:] - cen) ** 2)})
    return c


def member_h(w, r, starts=4, z_init=None, rng=np.random.default_rng(5)):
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
                and all(np.sum((p - w - s * D / 2) ** 2) <= 1 + 1e-10 for p in (x, y) for s in (1, -1))
                and np.min(hermite_slack(w, z)) >= -1e-10)
        if feas:
            v = np.sum((x - y) ** 2)
            if v > best:
                best, bz = v, z
        if best >= 1.0:
            break
    return best, bz

