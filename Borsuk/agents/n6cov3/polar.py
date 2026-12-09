#!/usr/bin/env python3
"""Exact dual checker for the uncentred positive-polar mixing slice."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from sys import argv
from typing import Protocol

from pool import Box, require
from rank2 import LIFTS, Vec, add, combine, mul, profile_weights

D = 10**9
K = 10**9
N = 21
CERT = Path(__file__).with_name("polar_cert.txt")


class Dual(Protocol):
    marginals: tuple[float, ...]


class LPResult(Protocol):
    success: bool
    ineqlin: Dual
    eqlin: Dual


def coefficients(w: Box) -> int:
    lo, hi = w
    k = round((lo + hi) * D / 2)
    require(F(k - 1, D) <= lo <= hi <= F(k + 1, D), "weight enclosure")
    return k


def forms(mutate: bool) -> tuple[tuple[Vec, ...], Vec, tuple[Vec, ...]]:
    eye = tuple(tuple(int(i == j) for i in range(N)) for j in range(N))
    c0 = tuple(eye[3 * j : 3 * j + 3] for j in range(3))
    c1 = c0 + (tuple(mul(-1, add(*(r[k] for r in c0))) for k in range(3)),)
    c = tuple(r + (mul(-1, add(*r)),) for r in c1)
    zero = mul(0, eye[0])
    drifts: list[tuple[tuple[Vec, ...], ...]] = []
    for side in range(2):
        es = [[zero for _ in range(4)] for _ in range(4)]
        for j, (r, s) in enumerate(combinations(range(4), 2)):
            v = eye[9 + 6 * side + j]
            es[r][s] = es[s][r] = v
            es[r][r] = add(es[r][r], mul(-1, v))
            es[s][s] = add(es[s][s], mul(-1, v))
        drifts.append(tuple(tuple(x) for x in es))
    e, f = drifts
    nonnegative = tuple(mul(D, row) for row in eye[9:])
    pp, qq = (tuple(map(coefficients, v)) for v in profile_weights())
    rows = list(nonnegative)
    for p, q in LIFTS:
        for j in range(4):
            if j not in p:
                ep = combine(pp, tuple(e[i][j] for i in p))
                cq = combine(qq, tuple(c[i][j] for i in q))
                rows.extend(zero if mutate else add(ep, mul(s, cq)) for s in (-1, 1))
            if j not in q:
                fq = combine(qq, tuple(f[i][j] for i in q))
                cp = combine(pp, tuple(c[j][i] for i in p))
                rows.extend(zero if mutate else add(fq, mul(s, cp)) for s in (-1, 1))
    norm = mul(2, add(*eye[9:]))
    targets = tuple(
        combine(s, row)
        for row, s in product(c, product((-1, 1), repeat=4))
        if abs(sum(s)) < 4
    )
    return tuple(rows), norm, targets


def valid(rows: tuple[Vec, ...], norm: Vec, target: Vec, beta: int, y: Vec) -> bool:
    if len(y) != len(rows) or min(y) < 0 or 25 * beta > 18 * K:
        return False
    residual = add(mul(K * D, target), combine(y, rows), mul(-D * beta, norm))
    error = sum(y) + sum(map(abs, residual))
    return 100 * error <= K * D


def generate() -> None:
    from warnings import filterwarnings

    from scipy.optimize import OptimizeWarning, linprog  # type: ignore[import-untyped]

    filterwarnings(
        "ignore", message="Unrecognized options detected", category=OptimizeWarning
    )
    rows, norm, targets = forms(False)
    lines: list[str] = []
    for k, target in enumerate(targets):
        res: LPResult = linprog(
            mul(-1, target),
            A_ub=[[-a / D for a in r] for r in rows],
            b_ub=[0] * len(rows),
            A_eq=[norm],
            b_eq=[1],
            bounds=[(None, None)] * N,
            method="highs",
            options={"threads": 1},
        )
        require(res.success, f"LP failed at {k}")
        beta = round(-K * float(res.eqlin.marginals[0]))
        y = tuple(round(-K * float(x)) for x in res.ineqlin.marginals)
        require(valid(rows, norm, target, beta, y), f"noncertified LP at {k}")
        lines.append(" ".join(map(str, (k, beta, *y))))
    CERT.write_text("\n".join(lines) + "\n", encoding="ascii")


def replay(mutate: bool) -> None:
    rows, norm, targets = forms(mutate)
    lines = iter(CERT.read_text(encoding="ascii").splitlines())
    require(len(targets) == 56 and len(rows) == 60, "LP coverage")
    for k, target in enumerate(targets):
        index, beta, *y = map(int, next(lines).split())
        require(
            index == k and valid(rows, norm, target, beta, tuple(y)),
            f"invalid polar witness {k}",
        )
    require(next(lines, None) is None, "trailing certificate data")
    print(
        "exact: 56 signed row bounds; polar cross L1 <= 73/24 times total diagonal loss"
    )


def main() -> None:
    require(
        argv[1:] in ([], ["--generate"], ["--mutate"]),
        "usage: polar.py [--generate|--mutate]",
    )
    if argv[1:] == ["--generate"]:
        generate()
    replay(argv[1:] == ["--mutate"])


if __name__ == "__main__":
    main()
