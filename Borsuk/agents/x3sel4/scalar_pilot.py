"""Numerical test of the scalar outer-vertex reduction, not an exclusion."""

# ruff: noqa: INP001
from math import acos, cos, degrees, pi, sqrt

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

type F = NDArray[np.float64]
T2 = .998001
L = .25
D = 2*pi/3


def _data(x: F) -> tuple[float, float, float, float, float]:
    r, beta, b, d, a, u = map(float, x)
    sq = a*a+b*b
    st = u*u+d*d
    c = sqrt(r-L*L)
    g = 2*pi-2*acos(1-1/(2*r))
    e = g-2*np.arcsin((1-2*r)/(2*sqrt(r)*c))
    near = (T2-2*r+2*L*L*cos(beta))/(2*c*c)
    mid1 = (T2-sq-r+2*b*L*cos(D-beta))/(2*a*c)
    mid2 = (T2-st-r+2*d*L*cos(D-beta))/(2*u*c)
    long = (1-sq-st+2*b*d*cos(D+beta))/(2*a*u)
    return float(e), near, mid1, mid2, long


def _acos(x: float) -> float:
    return acos(max(-1., min(1., x)))


def _con(x: F) -> F:
    r, _, b, d, a, u = x
    e, near, mid1, mid2, _ = _data(x)
    return np.array((r-a*a-b*b, r-u*u-d*d, 1-near, 1-mid1, 1-mid2, _acos(near)-e))


def _obj(x: F) -> float:
    e, _, mid1, mid2, long = _data(x)
    return _acos(long)+e-_acos(mid1)-_acos(mid2)


def _run() -> None:
    rand = np.random.default_rng(72)
    best = float('inf')
    for _ in range(20):
        initial = np.array((rand.uniform(.3042, .32), rand.uniform(pi/6, pi/3), .25, .25, .49, .49))
        res = minimize(_obj, initial,
                       bounds=((.3042, .329), (pi/6, pi/3), (.25, .52), (.25, .52), (.25, .55), (.25, .55)),
                       constraints=({'type': 'ineq', 'fun': _con},),
                       method='SLSQP', options={'ftol': 1e-11, 'maxiter': 500})
        if min(_con(res.x)) >= -1e-7 and res.fun < best:
            best = float(res.fun)
            print(f"margin={degrees(best):.9f}°  v={res.x}  angle data={_data(res.x)}")  # noqa: T201


if __name__ == '__main__':
    _run()
