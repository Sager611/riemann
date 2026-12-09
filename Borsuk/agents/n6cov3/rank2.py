#!/usr/bin/env python3
"""Rank-two face/face necessary conditions, with exact LP rejection checks."""

# /// script
# dependencies = []
# ///
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import lcm
from pathlib import Path
from sys import argv
from typing import Protocol

from pool import make, require

type Vec = tuple[int, ...]
type Signs = tuple[int, ...]
type Row = tuple[Vec, int]
type Rows = list[Row]
type Witness = tuple[tuple[int, int], ...]


class Ineqlin(Protocol):
    marginals: tuple[float, ...]


class LPResult(Protocol):
    success: bool
    fun: float
    ineqlin: Ineqlin


CERT = Path(__file__).with_name("rank2_cert.txt")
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
    return tuple(
        sum(a * x for a, x in zip(weights, col, strict=True))
        for col in zip(*rows, strict=True)
    )


def add(*v: Vec) -> Vec:
    return combine((1,) * len(v), v)


def mul(n: int, v: Vec) -> Vec:
    return tuple(n * a for a in v)


def mat(start: int, size: int) -> tuple[Vec, ...]:
    core = tuple(tuple(int(j == start + i) for j in range(size)) for i in range(4))
    a, b, c, d = core
    return (
        a,
        b,
        mul(-1, add(a, b)),
        c,
        d,
        mul(-1, add(c, d)),
        mul(-1, add(a, c)),
        mul(-1, add(b, d)),
        add(*core),
    )


def diag(m: tuple[Vec, ...], j: int) -> Vec:
    return mul(-1, m[4 * j])


def col(j: int) -> tuple[int, ...]:
    return j, 3 + j, 6 + j


def positives(s: Signs, ids: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(i for i in ids if s[i] > 0)


def drift(m: tuple[Vec, ...]) -> Rows:
    return [(m[k], 0) for k in range(9) if k % 4 != 0]


def balance(
    c: tuple[Vec, ...], s: Signs, sums: tuple[tuple[int, ...], ...], m: tuple[Vec, ...]
) -> Rows:
    rows: Rows = []
    for k, ids in enumerate(sums):
        p = positives(s, ids)
        pos = add(*(c[i] for i in p))
        d = diag(m, k)
        # Positive mass of a cross row/column versus its diagonal loss.
        rows.append(
            (
                (
                    add(pos, mul(-2, d))
                    if len(p) == 1
                    else add(mul(7, pos), mul(-26, d))
                ),
                0,
            )
        )
    return rows


def loosen(x: F, up: bool) -> int:
    scale = 10**7
    q = x * scale
    return -((-q.numerator) // q.denominator) if up else q.numerator // q.denominator


@cache
def profile_weights() -> tuple[tuple[tuple[F, F], ...], ...]:
    pa, qc, _ = make()[0]
    return pa[:2], qc[:2]


def omitted(
    m: tuple[Vec, ...], c: tuple[Vec, ...], sg: Signs, a: int, b: int, invert: bool
) -> Rows:
    u = tuple(i for i in range(4) if i != a)
    v = tuple(i for i in range(4) if i != b)
    weights = profile_weights()
    result: Rows = []
    for pair in LIFTS:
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
            if vecs:
                v0 = combine(tuple(coefs), tuple(vecs))
                result.append((mul(0, v0) if argv[1:] == ["--mutate"] else v0, 0))
    return result


def norm_row(c: tuple[Vec, ...], s: Signs) -> Vec:
    return add(*(c[i] for i in positives(s, tuple(range(9)))))


def block(
    m: tuple[Vec, ...], c: tuple[Vec, ...], s: Signs, a: int, b: int, flip: bool
) -> Rows:
    return (
        drift(m)
        + [(mul(s[k], c[k]), 0) for k in range(9)]
        + balance(c, s, tuple(map(col, range(3))), m)
        + omitted(m, c, s, a, b, flip)
    )


def system(a: int, b: int, flip: bool, s: Signs) -> Rows:
    if flip:
        a, b = b, a
    m, c = mat(0, 8), mat(4, 8)
    z = norm_row(c, s)
    return block(m, c, s, a, b, flip) + [(z, 1), (mul(-1, z), -1)]


def rejects(rows: Rows, y: Witness) -> bool:
    if not y or any(not 0 <= k < len(rows) or w <= 0 for k, w in y):
        return False
    rhs = sum(w * rows[k][1] for k, w in y)
    lhs = sum(abs(sum(w * rows[k][0][j] for k, w in y)) for j in range(8))
    return rhs > lhs


def propose(rows: Rows) -> Witness:
    from warnings import filterwarnings

    from scipy.optimize import OptimizeWarning, linprog  # type: ignore[import-untyped]

    scale = [max(1, abs(b), max(map(abs, a))) for a, b in rows]
    cs = [
        tuple(-x / s for x in a) + (-1.0,)
        for (a, _), s in zip(rows, scale, strict=True)
    ]
    bs = [-b / s for (_, b), s in zip(rows, scale, strict=True)]
    filterwarnings(
        "ignore", message="Unrecognized options detected", category=OptimizeWarning
    )
    out: LPResult = linprog(
        [0] * 8 + [1],
        A_ub=cs,
        b_ub=bs,
        bounds=[(-1, 1)] * 8 + [(None, None)],
        method="highs",
        options={"threads": 1},
    )
    require(out.success, "LP failed")
    if out.fun <= 1e-8:
        return ()
    common = lcm(*scale)
    y = tuple(
        (i, v * (common // s))
        for i, (m, s) in enumerate(zip(out.ineqlin.marginals, scale, strict=True))
        if (v := round(-float(m) * 10**10)) > 0
    )
    return y if rejects(rows, y) else ()


def generate() -> None:
    lines: list[str] = []
    for a, b in product(range(4), repeat=2):
        for flip in (False, True):
            trial: list[str] = []
            for s in SIGNS:
                y = propose(system(a, b, flip, s))
                if not y:
                    break
                trial.append(" ".join(str(x) for kw in y for x in kw))
            if len(trial) == len(SIGNS):
                lines += [f"{a} {b} {int(flip)}", *trial]
                break
        else:
            raise ValueError(f"unresolved singleton chart {a} {b}")
    CERT.write_text("\n".join(lines) + "\n", encoding="ascii")


def replay() -> None:
    lines = iter(CERT.read_text(encoding="ascii").splitlines())
    count = 0
    sides: list[tuple[int, int]] = []
    require(len(SIGNS) == 84, "sign sheet count")
    for a, b in product(range(4), repeat=2):
        i, j, side = map(int, next(lines).split())
        require((i, j) == (a, b) and side in (0, 1), "singleton chart omitted")
        if side:
            sides.append((a, b))
        for k, s in enumerate(SIGNS):
            witness = tuple(map(int, next(lines).split()))
            y = tuple(zip(witness[::2], witness[1::2], strict=True))
            require(
                rejects(system(a, b, bool(side), s), y),
                f"not an infeasibility certificate: {(a, b, side, k)}",
            )
            count += 1
    require(next(lines, None) is None, "trailing certificate data")
    print(
        f"exact: {count} infeasible sheets in 16 charts; "
        f"transverse-side checks: {sides}"
    )


def main() -> None:
    require(
        argv[1:] in ([], ["--generate"], ["--mutate"]),
        "usage: rank2.py [--generate|--mutate]",
    )
    if argv[1:] == ["--generate"]:
        generate()
    replay()


if __name__ == "__main__":
    main()
