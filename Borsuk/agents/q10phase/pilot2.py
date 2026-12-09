"""Numerical pilot: absolute top-cell diameter, relaxed or true azimuths."""
from math import cos, pi

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Vector = NDArray[np.float64]


def _m(a: float) -> float:
    return max(cos(a+2*pi*j/3) for j in range(3))


def _cons(v: Vector, *, relaxed: bool) -> list[float]:
    out: list[float] = []
    for i in (0, 1):
        s, h, z, t = v[4*i:4*i+4]
        a = .5 if relaxed else _m(float(v[8+i]))
        r2 = z*z + t*t
        out.extend([1-s*s-3*h*h-r2, 3-(s-1)**2-3*h*h-r2,
                    3-(s+.5)**2-3*(h+.5)**2-r2, s-h, s+z-a*t-.4])
    return out


def _d2(v: Vector, *, relaxed: bool) -> float:
    s, h, z, t, u, k, p, v1 = v[:8]
    dot = -1.0 if relaxed else cos(float(v[8]-v[9]))
    return float((s-u)**2+3*(h+k)**2+(z-p)**2+t*t+v1*v1-2*t*v1*dot)


def _main() -> None:
    rng = np.random.default_rng(105)
    for relaxed in (True, False):
        box = [(0, 1), (0, .5), (-1, 1), (0, 1)]*2
        if not relaxed:
            box.extend([(0, 2*pi)]*2)
        best: Vector | None = None
        for _ in range(8):
            start = np.array([rng.uniform(a, b) for a, b in box])
            fit = minimize(lambda v: -_d2(v, relaxed=relaxed), start, bounds=box,
                           constraints=[{"type":"ineq", "fun": lambda v: _cons(v, relaxed=relaxed)}],
                           method="SLSQP", options={"maxiter":200,"ftol":1e-10})
            cand: Vector = fit.x
            if min(_cons(cand, relaxed=relaxed)) < -1e-7:
                continue
            if best is None or _d2(cand, relaxed=relaxed) > _d2(best, relaxed=relaxed):
                best = cand
        if best is not None:
            print(relaxed, _d2(best, relaxed=relaxed), best)


if __name__ == "__main__":
    _main()
