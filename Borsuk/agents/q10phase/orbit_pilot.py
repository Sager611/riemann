"""Numerical decision pilot for one octahedral diameter-pair family."""
from itertools import product
from math import pi, sqrt

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation

Array = NDArray[np.float64]
A = np.array([[1., 0.], [-.5, sqrt(3)/2], [-.5, -sqrt(3)/2]])
F = np.column_stack((A, np.zeros(3)))


def design() -> Array:
    x: list[Array] = []
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        for ep, eq in product((-1, 1), repeat=2):
            b = np.zeros(3)
            b[j], b[k] = sqrt(3/8)*ep, sqrt(3/8)*eq
            x.append(np.r_[-A[i]/2, b])
            for er in (-1, 1):
                b1 = b * (2*sqrt(19)/25)/sqrt(3/8)
                b1[i] = er*51/(50*sqrt(3))
                x.append(np.r_[-3*A[i]/10, b1])
                b2 = b * sqrt(2189/15000)/sqrt(3/8)
                b2[i] = er*31/(50*sqrt(3))
                x.append(np.r_[-3*A[i]/5, b2])
        for ep in (-1, 1):
            b = np.zeros(3)
            b[i] = ep*sqrt(3)/2
            x.append(np.r_[A[i]/2, b])
    return np.array(x)


def regression() -> Array:
    x: list[Array] = []
    resid = np.array([[0.,0.,0.,0.,1.],[1.,0.,0.,0.,0.],[0.,1.,0.,0.,0.]])
    for i in range(3):
        f = F[i]
        g = np.cross([0.,0.,1.], f)
        for s in (-1, 1):
            x.append(np.r_[0., 0., f/2+s*g/sqrt(2)] + s*resid[i]/2)
    return np.array(x)


class Problem:
    def __init__(self, x: Array) -> None:
        self.b = x[:, 2:]
        self.l = np.max(x[:,:2]@A.T, axis=1)
        d = np.sum((x[:,None,:]-x[None,:,:])**2, axis=2)
        if np.max(d) > 3 + 1e-9:
            raise ValueError("inadmissible pilot")
        self.i, self.j = np.where(np.triu(d >= 3-1e-9, k=1))

    def badness(self, r: Array) -> float:
        b = self.b@r
        p = b@F.T
        g = np.minimum(.4+p-(self.l+b[:,2])[:,None], p-np.maximum(np.roll(p,1,axis=1),np.roll(p,-1,axis=1)))
        return float(np.max(np.minimum(g[self.i],g[self.j])))


def main() -> None:
    control = Problem(regression())
    print("regression: base / spin 60:", control.badness(np.eye(3)), control.badness(Rotation.from_rotvec([0,0,pi/3]).as_matrix()))
    p = Problem(design())
    frames = Rotation.random(2000, random_state=np.random.default_rng(107)).as_matrix()
    scores = np.array([p.badness(r) for r in frames])
    print("points / edges", len(p.b), len(p.i), "sample min", min(scores))
    best = (float("inf"), np.eye(3))
    for i in np.argsort(scores)[:8]:
        r = frames[i]
        fit = minimize(lambda t: p.badness(r @ Rotation.from_rotvec(t).as_matrix()), np.zeros(3), method="Nelder-Mead",
                       options={"maxiter":320,"xatol":1e-9,"fatol":1e-9,"initial_simplex":np.r_[np.zeros((1,3)),.07*np.eye(3)]})
        if fit.fun < best[0]:
            best = (float(fit.fun), r @ Rotation.from_rotvec(fit.x).as_matrix())
    print("best", best)


def augment() -> None:
    anchors = np.r_[design(), np.c_[A, np.zeros((3,3))]]
    c = np.ones(3)/sqrt(3)
    f = (3*np.eye(3)-1)/sqrt(6)
    rng = np.random.default_rng(108)

    def cons(v: Array) -> Array:
        y = v.reshape(2,5)
        p = y[:,2:] @ f.T
        gap = .4+p[:,0]-y[:,2:]@c
        return np.r_[1-np.sum(y*y, axis=1), (3-np.sum((y[:,None,:]-anchors[None,:,:])**2, axis=2)).ravel(),
                     (gap[:,None]-y[:,:2]@A.T).ravel(), (p[:,0,None]-p[:,1:]).ravel()]

    def obj(v: Array) -> float:
        return -float(np.sum((v[:5]-v[5:])**2))

    best: tuple[float, Array] = (0., np.zeros(10))
    for _ in range(12):
        fit = minimize(obj, rng.normal(size=10)*.3, method="SLSQP", constraints=[{"type":"ineq", "fun":cons}],
                       options={"maxiter":220, "ftol":1e-10})
        if min(cons(fit.x)) >= -1e-7 and -fit.fun > best[0]:
            best = (float(-fit.fun), fit.x)
    print("anchored diagonal-cell maximum, numerical:", best)


if __name__ == "__main__":
    main()
