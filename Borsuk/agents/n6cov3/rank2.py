#!/usr/bin/env python3
"""Rank-two face/face necessary conditions, with exact LP rejection checks."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///
from fractions import Fraction as F
from functools import cache
from itertools import product
from sys import argv
from warnings import filterwarnings

import numpy as np
from scipy.optimize import OptimizeWarning, linprog

from pool import make, require

type Vec = tuple[int, ...]
type Signs = tuple[int, ...]
type Row = tuple[Vec, int]
type Rows = list[Row]

LIFTS = (
    ((0, 1), (0, 1)),
    ((2, 3), (0, 1)),
    ((0, 1), (0, 2)),
    ((2, 3), (0, 3)),
    ((2, 1), (1, 2)),
    ((0, 3), (1, 3)),
)


def signs() -> tuple[Signs, ...]:
    triples = tuple(p for p in product((-1, 1), repeat=3) if abs(sum(p)) == 1)
    return tuple(
        a + b + c
        for a, b, c in product(triples, repeat=3)
        if len({a, b, c}) == 3
        and len(set(zip(a, b, c, strict=True))) == 3
        and all(abs(x + y + z) == 1 for x, y, z in zip(a, b, c, strict=True))
    )


SIGNS = signs()


def combine(weights: tuple[int, ...], rows: tuple[Vec, ...]) -> Vec:
    return tuple(sum(a * x for a, x in zip(weights, col, strict=True)) for col in zip(*rows, strict=True))


def add(*v: Vec) -> Vec:
    return combine((1,) * len(v), v)


def mul(n: int, v: Vec) -> Vec:
    return tuple(n * a for a in v)


def mat(start: int, size: int) -> tuple[Vec, ...]:
    core = tuple(tuple(int(j == start + i) for j in range(size)) for i in range(4))
    a, b, c, d = core
    return a, b, mul(-1, add(a, b)), c, d, mul(-1, add(c, d)), mul(-1, add(a, c)), mul(-1, add(b, d)), add(*core)


def diag(m: tuple[Vec, ...], j: int) -> Vec:
    return mul(-1, m[4 * j])


def col(j: int) -> tuple[int, ...]:
    return j, 3 + j, 6 + j


def row(j: int) -> tuple[int, ...]:
    return 3 * j, 3 * j + 1, 3 * j + 2


def positives(s: Signs, ids: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(i for i in ids if s[i] > 0)


def drift(m: tuple[Vec, ...]) -> Rows:
    return [(m[k], 0) for k in range(9) if k % 4 != 0]


def balance(c: tuple[Vec, ...], s: Signs, sums: tuple[tuple[int, ...], ...], m: tuple[Vec, ...]) -> Rows:
    rows: Rows = []
    for k, ids in enumerate(sums):
        p = positives(s, ids)
        pos = add(*(c[i] for i in p))
        d = diag(m, k)
        # Positive mass of a cross row/column versus its diagonal loss.
        rows.append(((add(pos, mul(-2, d)) if len(p) == 1 else add(mul(7, pos), mul(-26, d))), 0))
    return rows


def loosen(x: F, up: bool) -> int:
    scale = 10**7
    q = x * scale
    return -((-q.numerator) // q.denominator) if up else q.numerator // q.denominator


@cache
def profile_weights() -> tuple[tuple[tuple[F, F], ...], ...]:
    pa, qc, _ = make()[0]
    return pa[:2], qc[:2]


def omitted(m: tuple[Vec, ...], c: tuple[Vec, ...], sg: Signs, a: int, b: int, invert: bool) -> Rows:
    u = tuple(i for i in range(4) if i != a)
    v = tuple(i for i in range(4) if i != b)
    weights = profile_weights()
    result: Rows = []
    for l, pair in enumerate(LIFTS):
        p, q = pair[::-1] if invert else pair
        wx, wy = weights[::-1] if invert else weights
        for j, ij in enumerate(u):
            if ij in p:
                continue
            vecs: list[Vec] = []
            coefs: list[int] = []
            for pp, w in zip(p, wx, strict=True):
                if pp in u:
                    k = u.index(pp) * 3 + j
                    vecs.append(m[k])
                    coefs.append(loosen(w[1], True))
            for qq, w in zip(q, wy, strict=True):
                if qq in v:
                    k = v.index(qq) * 3 + j
                    vecs.append(c[k])
                    coefs.append(loosen(w[1] if sg[k] > 0 else w[0], sg[k] > 0))
            if vecs and not ("--mutate" in argv and l >= 0):
                result.append((combine(tuple(coefs), tuple(vecs)), 0))
    return result


def norm_row(c: tuple[Vec, ...], s: Signs) -> Vec:
    return add(*(c[i] for i in positives(s, tuple(range(9)))))


def block(m: tuple[Vec, ...], c: tuple[Vec, ...], s: Signs, a: int, b: int, flip: bool) -> Rows:
    return drift(m) + [(mul(s[k], c[k]), 0) for k in range(9)] + balance(c, s, tuple(map(col, range(3))), m) + omitted(m, c, s, a, b, flip)


def excludes(rows: Rows) -> bool:
    scale = [max(1, abs(b), max(map(abs, a))) for a, b in rows]
    cs = np.array([tuple(-x / s for x in a) + (-1.0,) for (a, _), s in zip(rows, scale, strict=True)])
    bs = np.array([-b / s for (_, b), s in zip(rows, scale, strict=True)])
    size = len(rows[0][0])
    filterwarnings("ignore", message="Unrecognized options detected", category=OptimizeWarning)
    out = linprog([0] * size + [1], A_ub=cs, b_ub=bs, bounds=[(-1, 1)] * size + [(None, None)], method="highs", options={"threads": 1})
    require(out.success, "LP failed")
    if out.fun <= 1e-8:
        return False
    # The floating oracle is only for finding nonnegative rational multipliers.
    y = tuple(F(max(0, round(-float(m) * 10**10)), s) for m, s in zip(out.ineqlin.marginals, scale, strict=True))
    rhs = sum(w * r[1] for w, r in zip(y, rows, strict=True))
    err = sum(abs(sum(w * r[0][j] for w, r in zip(y, rows, strict=True))) for j in range(size))
    return rhs > err


def independent(a: int, b: int, flip: bool) -> tuple[Signs, ...]:
    m, c = mat(0, 8), mat(4, 8)
    survivors: list[Signs] = []
    for s in SIGNS:
        z = norm_row(c, s)
        rows = block(m, c, s, a, b, flip) + [(z, 1), (mul(-1, z), -1)]
        if not excludes(rows):
            survivors.append(s)
    return tuple(survivors)


def joint(a: int, b: int, cs: Signs, bs: Signs) -> bool:
    m, n, c, v = (mat(start, 16) for start in range(0, 16, 4))
    z = add(norm_row(c, cs), norm_row(v, bs))
    rr = tuple(map(row, range(3)))
    rows = block(m, c, cs, a, b, False) + block(n, v, bs, b, a, True)
    rows += balance(c, cs, rr, n) + balance(v, bs, rr, m) + [(z, 1), (mul(-1, z), -1)]
    for i, j in product(range(3), repeat=2):
        d = add(diag(m, i), diag(n, j))
        k, l = 3 * j + i, 3 * i + j
        x, y = c[k], v[l]
        rows.append((add(d, mul(-3 if cs[k] > 0 else -4, x), mul(-3 if bs[l] > 0 else -4, y)), 0))
        rows.append((add(mul(2, d), mul(4 if cs[k] > 0 else 3, x), mul(4 if bs[l] > 0 else 3, y)), 0))
    return excludes(rows)


def main() -> None:
    print("sign sheets", len(SIGNS), flush=True)
    residual: list[tuple[int, int, tuple[Signs, ...], tuple[Signs, ...]]] = []
    for a, b in product(range(4), repeat=2):
        c = independent(a, b, False)
        d = independent(b, a, True) if c else ()
        print((a, b), len(c), len(d), flush=True)
        if c and d:
            residual.append((a, b, c, d))
    if "--independent" in argv:
        return
    for a, b, c, d in residual:
        count = sum(not joint(a, b, s, t) for s, t in product(c, d))
        print("joint unresolved", (a, b), count, "/", len(c) * len(d), flush=True)


if __name__ == "__main__":
    main()
