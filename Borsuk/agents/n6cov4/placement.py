#!/usr/bin/env python3
"""Numerical proposal only: degree-two product relaxation in the matched chart."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///
from collections import defaultdict
from itertools import chain, combinations_with_replacement, product
from math import isqrt
from sys import argv

import numpy as np
from scipy.optimize import linprog  # type: ignore[import-untyped]
from scipy.sparse import coo_matrix  # type: ignore[import-untyped]

N = 36
SCALE = 10**6
LIFTS = (((0, 1), (0, 1)), ((2, 3), (0, 1)), ((0, 1), (0, 2)),
         ((2, 3), (0, 3)), ((2, 1), (1, 2)), ((0, 3), (1, 3)))
type Poly = dict[tuple[int, ...], int]
ONE: Poly = {(): 1}
MONOMIALS = tuple(chain([()], ((i,) for i in range(N)), combinations_with_replacement(range(N), 2)))
INDEX = {term: i for i, term in enumerate(MONOMIALS)}


def lin(*terms: tuple[int, Poly]) -> Poly:
    coefficients: defaultdict[tuple[int, ...], int] = defaultdict(int)
    for scale, p in terms:
        for term, value in p.items():
            coefficients[term] += scale * value
    return {term: c for term, c in coefficients.items() if c}


def mul(p: Poly, q: Poly) -> Poly:
    coefficients: defaultdict[tuple[int, ...], int] = defaultdict(int)
    for (a, c), (b, d) in product(p.items(), q.items()):
        coefficients[tuple(sorted(a + b))] += c * d
    return {term: c for term, c in coefficients.items() if c}


def matrix() -> list[list[Poly]]:
    w: list[list[Poly]] = [[{} for _ in range(8)] for _ in range(8)]
    for b, c in product(range(2), repeat=2):
        i, j = 4 * b, 4 * c
        for k, l in product(range(3), repeat=2):
            w[i + k][j + l] = {(18 * b + 9 * c + 3 * k + l,): 1}
        for k in range(3):
            w[i + k][j + 3] = lin((1, ONE), *((-1, w[i + k][j + l]) for l in range(3)))
            w[i + 3][j + k] = lin((1, ONE), *((-1, w[i + l][j + k]) for l in range(3)))
        w[i + 3][j + 3] = lin((-2, ONE), *((1, w[i + k][j + l]) for k, l in product(range(3), repeat=2)))
    return w


def brackets() -> tuple[int, int, int, int]:
    t0 = isqrt(61 * SCALE**2 // 242)
    t1 = t0 + 1
    # (2a-1)^2 = 4t - 224/121.
    a0 = (SCALE + isqrt((484 * t0 - 224 * SCALE) * SCALE // 121)) // 2
    a1 = (SCALE + isqrt((484 * t1 - 224 * SCALE) * SCALE // 121)) // 2 + 1
    return a0, a1, t0, t1


def lp(keep_lifts: bool) -> None:
    w = matrix()
    a0, a1, t0, t1 = brackets()
    rows: list[int] = []
    cols: list[int] = []
    data: list[float] = []
    rhs: list[float] = []

    def add(p: Poly, scale: int) -> None:
        # Enter p >= 0 as -p_nonconstant <= p_constant.
        i = len(rhs)
        rhs.append(p.get((), 0) / scale)
        for term, value in p.items():
            if term:
                rows.append(i)
                cols.append(INDEX[term] - 1)
                data.append(-value / scale)

    gs: list[tuple[Poly, int]] = [(p, 1) for row in w for p in row]
    gs.extend(
        (lin((25, w[i][i]), (-21, ONE)), 25) if i == j
        else (lin((25, ONE), (-42, w[i][j])), 42)
        for i, j in product(range(8), repeat=2) if i == j or i // 4 != j // 4
    )
    if keep_lifts:
        for p, q in LIFTS:
            for j in range(8):
                if j in p or j - 4 in q:
                    continue
                gs.append((lin((4 * a1, w[p[0]][j]), (4 * (SCALE - a0), w[p[1]][j]),
                               (4 * t1, w[4 + q[0]][j]), (4 * (SCALE - t0), w[4 + q[1]][j]),
                               (-SCALE, ONE)), 4 * SCALE))
    eq: list[tuple[Poly, int]] = []
    for mat in (w, list(map(list, zip(*w, strict=True)))):
        for i, j in combinations_with_replacement(range(8), 2):
            target = 5 if i == j else (1 if i // 4 == j // 4 else 2)
            g = lin((-target, ONE), *((4, mul(x, y)) for x, y in zip(mat[i], mat[j], strict=True)))
            eq.append((g, 4))
    for g, s in gs:
        add(g, s)
    for (g, s), (h, t) in combinations_with_replacement(gs, 2):
        add(mul(g, h), s * t)
    for g, s in eq:
        add(g, s)
        add(lin((-1, g)), s)
    obj = lin(*((1, w[i][i]) for i in range(8)))
    c = np.zeros(len(MONOMIALS) - 1)
    for term, value in obj.items():
        if term:
            c[INDEX[term] - 1] = value
    mat = coo_matrix((data, (rows, cols)), shape=(len(rhs), len(c))).tocsc()
    print(f"LP {mat.shape}, nnz={mat.nnz}; lift rows {keep_lifts}", flush=True)
    use_ipm = "--ipm" in argv
    result = linprog(c, A_ub=mat, b_ub=np.array(rhs), bounds=(0, 1), method="highs-ipm" if use_ipm else "highs-ds", options={"time_limit": 39 if use_ipm else 15})
    if result.success:
        print(f"numerical upper bound on total loss: {8 - obj.get((), 0) - result.fun:.12g}")
    else:
        print(f"numerical result: {result.message}")


if __name__ == "__main__":
    lp("--anchors" not in argv)
