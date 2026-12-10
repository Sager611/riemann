"""Numerical falsification pilot for the coupled repeated-match cut."""

# ruff: noqa: INP001
from collections.abc import Callable
from itertools import combinations
from math import acos, asin, cos, pi, radians, sin, sqrt
from sys import stdout

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Array = NDArray[np.float64]
T2 = 0.998001
L = 0.25
RANGE = (0.329, 0.3313)


def setup(r: float, frac: float) -> tuple[float, float, float, float, float]:
    """Return the small gap, other gap, saturated depth and angle floor."""
    cap = acos(1 - 1 / (2 * r))
    least, mid = 2 * pi - 2 * cap, pi - cap / 2
    g = least + frac * (mid - least)
    k = 2 * pi - cap - g
    c = sqrt(r - L**2)
    p = asin((1 - 2 * r) / (2 * sqrt(r) * c))
    h = max(0.0, (2 * c**2 * cos(k - 2 * p) - T2 + 2 * r) / (2 * L**2))
    eta = radians(0.5)
    return g, k, c, p, h * cos(eta) + sqrt(1 - h**2) * sin(eta)


def actual(x: Array) -> Array:
    """Feasibility margins for retuning the symmetric four-point fixture."""
    r, frac, b, f, a, z, u, v = map(float, x)
    g, k, _, _, h = setup(r, frac)
    t = acos(-h)
    angles = (-g / 2, g / 2, g / 2 + k)
    contacts = [(sqrt(r) * cos(p), sqrt(r) * sin(p), 0.0, 0.0) for p in angles]
    data = (
        (a, -u, b, 0.0),
        (z, -v, f, radians(120)),
        (z, v, f, t),
        (a, u, b, radians(120) + t),
    )
    pts = np.array(
        [(w * cos(p), w * sin(p), d * cos(q), d * sin(q)) for w, p, d, q in data],
    )
    margins = [r - float(p @ p) for p in pts]
    points = np.vstack((np.array(contacts), pts))
    for i, j in combinations(range(len(points)), 2):
        if i < len(contacts) and j < len(contacts):
            continue
        diff = points[i] - points[j]
        dist = float(diff @ diff)
        margins.append(1 - dist)
        if (i, j) in {(3, 5), (4, 6)}:
            margins.append(dist - T2)
    for i, owner in enumerate((0, 0, 1, 1)):
        margins.extend(
            float(pts[i] @ (points[owner] - points[j])) for j in range(3) if j != owner
        )
    return np.array(margins, dtype=np.float64)


def relaxation(x: Array, *, loose: bool = False) -> Array:
    """Signed-deficit necessary conditions with both actual inner depths."""
    r, frac, a, b, f, z, d, j = map(float, x)
    g, _, _, _, h = setup(r, frac)
    a2, z2 = a**2 + b**2, z**2 + d**2
    p = (1 - r - a2) / (2 * sqrt(r) * a)
    q = (1 - r - z2) / (2 * sqrt(r) * z)
    c, t = sqrt(r - f**2), sqrt(r - j**2)
    pf, pj = ((1 - 2 * r) / (2 * sqrt(r) * w) for w in (c, t))
    qf = (T2 - a2 - r - 2 * h * b * (sqrt(r) if loose else f)) / (2 * a * c)
    qj = (T2 - z2 - r - 2 * h * d * (sqrt(r) if loose else j)) / (2 * z * t)
    cosine_caps = (1 - qf, 1 - qj)
    p, q, pf, pj, qf, qj = (max(0.0, min(w, 1.0)) for w in (p, q, pf, pj, qf, qj))
    p, q, pf, pj = map(asin, (p, q, pf, pj))
    e, k = acos(qf), acos(qj)
    long = h / 2 - sqrt(3) / 2 * sqrt(1 - h**2)
    cap = (1 - a2 - z2 + 2 * b * d * long) / (2 * a * z)
    span = max(e + k + pf + pj - g, p + q - g, 0.0)
    return np.array(
        (r - a2, r - z2, *cosine_caps, e + p + pf - g, k + q + pj - g, cap - cos(span)),
    )


def run(
    fn: Callable[[Array], Array], x: Array, bounds: list[tuple[float, float]],
) -> None:
    """Maximize the worst necessary margin from a small fixed family of starts."""
    rng = np.random.default_rng(159)
    best: tuple[float, Array] | None = None
    for i in range(16):
        start = (
            x
            if i == 0
            else np.clip(x + rng.normal(0, 0.025, len(x)), *np.array(bounds).T)
        )
        res = minimize(
            lambda y: -y[-1],
            np.r_[start, -0.02],
            method="SLSQP",
            bounds=[*bounds, (-1.0, 1.0)],
            constraints=[{"type": "ineq", "fun": lambda y: fn(y[:-1]) - y[-1]}],
            options={"maxiter": 180, "ftol": 1e-12},
        )
        score = float(min(fn(res.x[:-1])))
        if best is None or score > best[0]:
            best = score, res.x[:-1]
    if best is None:
        msg = "no pilot run"
        raise ValueError(msg)
    stdout.write(f"{fn.__name__}: worst margin {best[0]:.9f}; parameters {best[1]}\n")
    if fn is actual:
        r, frac, b, f, a, _z, _u, _v = best[1]
        check = relaxation(np.array((r, frac, a, b, f, a, b, f)))
        stdout.write(f"corresponding relaxation margins {check}\n")


def loose_outer(x: Array) -> Array:
    """Try the previous radius-only relaxation for inner transverse depths."""
    return relaxation(x, loose=True)


def main() -> None:
    """Test one actual fixture family and the wider scalar relaxation."""
    run(
        actual,
        np.array((0.329, 0.95, 0.251, 0.251, 0.433, 0.516, 1.57, 1.16)),
        [
            RANGE,
            (0, 1),
            *([(0.250001, 0.49)] * 2),
            *([(0.30, 0.521)] * 2),
            (1.25, 1.96),
            (1.0, 1.45),
        ],
    )
    x = np.array((0.329, 0.95, 0.433, 0.25, 0.25, 0.433, 0.25, 0.25))
    bounds = [
        RANGE,
        (0, 1),
        (0.29, 0.521),
        (0.25, 0.49),
        (0.25, 0.49),
        (0.29, 0.521),
        (0.25, 0.49),
        (0.25, 0.49),
    ]
    run(relaxation, x, bounds)
    run(loose_outer, x, bounds)


if __name__ == "__main__":
    main()
