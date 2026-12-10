"""Scalar moment discriminator for the five-point star-plus-pair, numerical only."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///

from itertools import combinations
from sys import argv

import numpy as np
from chain_check import B, C
from numpy.typing import NDArray
from scipy.optimize import minimize

Vec = NDArray[np.float64]
GATE = 3 / 16 + float(C * C) / 2 - float(C) / 4
K = 5
EDGES = ((0, 2), (0, 4), (1, 2), (1, 3), (2, 3), (2, 4), (3, 4))
MISSING = ((0, 1), (0, 3), (1, 4))
MONO = ((0, 2), (1, 2), (3, 4))
SIGN = np.array([1, 1, -1, 1, -1])
SUBSETS = tuple(s for k in range(2, 6) for s in combinations(range(K), k))


def constraints(v: Vec) -> Vec:
    """Moment masses, product bounds, missing edges and centred planar Gram PSD."""
    a, h, miss, d = v[:5], v[5:10], v[10:13], v[13]
    s = SIGN * h
    w = 1 + 8 * a
    dist = np.zeros((K, K))
    for i, j in EDGES:
        dist[i, j] = dist[j, i] = 1 - d
    for (i, j), b in zip(MISSING, miss, strict=True):
        dist[i, j] = dist[j, i] = b
    gram = 1 - dist + 8 * np.outer(a, a) - 2 * np.outer(s, s)
    peak = np.diag(gram) / w
    near = [(gram[i, j] - peak[i] * peak[j]) for i, j in MONO]
    v_sum = [7*len(t)/16 - sum(a[list(t)]) - np.sum(dist[np.ix_(t,t)])/(2*len(t)) for t in SUBSETS]
    return np.hstack((7/16-h*h-a, 0.5-GATE + (1+2*float(C))*a - 2*float(B)*h, gram.ravel(), near,
                      np.linalg.eigvalsh(gram - np.outer(w,w)/8), v_sum))


def simple(v: Vec) -> Vec:
    """Five scalar moments only: opposite gates, three triangles, signed products."""
    a, h, d = v[:5], v[5:10], v[-1]
    w = 1 + 8*a
    s = SIGN*h
    p = (1-2*h*h+8*a*a)/w
    tri = ((0, 2, 4), (1, 2, 3), (2, 3, 4))
    terms = [d+8*a[i]*a[j]-2*s[i]*s[j]-(p[i]*p[j] if (i,j) in MONO else 0) for i,j in EDGES]
    moment = [5/16+d-sum(a[list(t)])-sum(s[list(t)])**2/3 for t in tri]
    projection = [1/2+d-np.sum((s[list(t)] - np.mean(s[list(t)]))**2) for t in tri]
    return np.hstack((7/16-h*h-a, 0.5-GATE + (1+2*float(C))*a - 2*float(B)*h, terms, moment, projection))


def main() -> None:
    """Minimise an equal deficit on required edges; zero leaves the exact route unclosed."""
    rng = np.random.default_rng(52)
    best = 1.0
    mode = argv[1] if len(argv) == 2 else ""

    def interior(x: Vec) -> Vec:
        return simple(np.append(x[:-1], 0.0)) - x[-1]

    con = {"--simple": simple, "--interior": interior}.get(mode, constraints)
    for _ in range(8):
        seed = np.hstack((rng.uniform(0.02, 0.17, 5), rng.uniform(0.1, 0.42, 5), [0.4, 0.5, 0.5, 0.12]))
        r = minimize(lambda x: float(-x[-1] if mode == "--interior" else x[-1]), seed, method="SLSQP", constraints=({"type": "ineq", "fun": con},),
                     bounds=[(-0.02, 7/16)]*5 + [(0, float(1-B))]*5 + [(0,1)]*3 + ([(-0.5, 0.5)] if mode == "--interior" else [(0, 0.5)]),
                     options={"ftol": 5e-10, "maxiter": 150})
        val = float(-r.x[-1] if mode == "--interior" else r.x[-1])
        if min(con(r.x)) > -1e-7 and val < best:
            best = val
            print(f"Five-point scalar deficit {best:.9f}; a, heights, missing distances: {r.x[:-1]}")
            if best < 5e-5:
                break


if __name__ == "__main__":
    main()
