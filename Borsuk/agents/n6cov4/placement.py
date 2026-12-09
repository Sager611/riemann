#!/usr/bin/env python3
"""Exact degree-two placement certificate; SciPy is only a dual proposer."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from itertools import chain, combinations_with_replacement, product
from math import isqrt, lcm
from pathlib import Path

N = 36
SCALE = 10**9
MULTIPLIER_SCALE = 10**12
CERT = Path(__file__).with_suffix(".txt")
LIFTS = (
    ((0, 1), (0, 1)),
    ((2, 3), (0, 1)),
    ((0, 1), (0, 2)),
    ((2, 3), (0, 3)),
    ((2, 1), (1, 2)),
    ((0, 3), (1, 3)),
)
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
        for k, v in product(range(3), repeat=2):
            w[i + k][j + v] = {(18 * b + 9 * c + 3 * k + v,): 1}
        for k in range(3):
            w[i + k][j + 3] = lin((1, ONE), *((-1, w[i + k][j + v]) for v in range(3)))
            w[i + 3][j + k] = lin((1, ONE), *((-1, w[i + v][j + k]) for v in range(3)))
        w[i + 3][j + 3] = lin(
            (-2, ONE), *((1, w[i + k][j + v]) for k, v in product(range(3), repeat=2))
        )
    return w


def brackets() -> tuple[int, int, int, int]:
    t0 = isqrt(61 * SCALE**2 // 242)
    t1 = t0 + 1
    # (2a-1)^2 = 4t - 224/121.
    a0 = (SCALE + isqrt((484 * t0 - 224 * SCALE) * SCALE // 121)) // 2
    a1 = (SCALE + isqrt((484 * t1 - 224 * SCALE) * SCALE // 121)) // 2 + 1
    tl, th = Fraction(t0, SCALE), Fraction(t1, SCALE)
    al, ah = Fraction(a0, SCALE), Fraction(a1, SCALE)
    if not (
        tl**2 <= Fraction(61, 242) <= th**2
        and (2 * al - 1) ** 2 <= 4 * tl - Fraction(224, 121)
        and (2 * ah - 1) ** 2 >= 4 * th - Fraction(224, 121)
        and al >= Fraction(1, 2)
    ):
        raise SystemExit("bad outward lift weights")
    return a0, a1, t0, t1


def check_majority() -> None:
    def cap(m: Fraction) -> Fraction:
        return m * m + (1 - m) ** 2

    steps = (
        Fraction(3, 4),
        Fraction(81, 100),
        Fraction(83, 100),
        Fraction(837, 1000),
        Fraction(839, 1000),
        Fraction(21, 25),
    )
    for m, target in zip(steps[:-1], steps[1:], strict=True):
        if cap(target) + cap(1 / (2 * m)) >= Fraction(5, 4):
            raise SystemExit("bad majority step")


def system(mutate: bool) -> tuple[Poly, list[tuple[Poly, int]]]:
    w = matrix()
    a0, a1, t0, t1 = brackets()
    gs: list[tuple[Poly, int]] = [(p, 1) for row in w for p in row]
    gs.extend(
        (lin((25, w[i][i]), (-21, ONE)), 25) if i == j else (lin((25, ONE), (-42, w[i][j])), 42)
        for i, j in product(range(8), repeat=2)
        if i == j or i // 4 != j // 4
    )
    for p, q in LIFTS:
        for j in range(8):
            if j in p or j - 4 in q:
                continue
            g = lin(
                (4 * a1, w[p[0]][j]),
                (4 * (SCALE - a0), w[p[1]][j]),
                (4 * t1, w[4 + q[0]][j]),
                (4 * (SCALE - t0), w[4 + q[1]][j]),
                (-SCALE, ONE),
            )
            gs.append(({} if mutate else g, 4 * SCALE))
    eq: list[tuple[Poly, int]] = []
    for mat in (w, list(map(list, zip(*w, strict=True)))):
        for i, j in combinations_with_replacement(range(8), 2):
            target = 5 if i == j else (1 if i // 4 == j // 4 else 2)
            g = lin((-target, ONE), *((4, mul(x, y)) for x, y in zip(mat[i], mat[j], strict=True)))
            eq.append((g, 4))
    rows = gs + [(mul(g, h), s * t) for (g, s), (h, t) in combinations_with_replacement(gs, 2)]
    for g, scale in eq:
        rows.extend(((g, scale), (lin((-1, g)), scale)))
    return lin((8, ONE), *((-1, w[i][i]) for i in range(8))), rows


def propose(loss: Poly, rows: list[tuple[Poly, int]]) -> list[tuple[int, int]]:
    import numpy as np
    from scipy.optimize import linprog  # type: ignore[import-untyped]
    from scipy.sparse import coo_matrix  # type: ignore[import-untyped]

    ii: list[int] = []
    jj: list[int] = []
    data: list[float] = []
    rhs: list[float] = []
    for i, (p, scale) in enumerate(rows):
        rhs.append(p.get((), 0) / scale)
        for term, value in p.items():
            if term:
                ii.append(i)
                jj.append(INDEX[term] - 1)
                data.append(-value / scale)
    c = np.array([-loss.get(term, 0) for term in MONOMIALS[1:]], dtype=float)
    mat = coo_matrix((data, (ii, jj)), shape=(len(rows), len(c))).tocsc()
    print(f"LP {mat.shape}, nnz={mat.nnz}", flush=True)
    result = linprog(
        c,
        A_ub=mat,
        b_ub=np.array(rhs),
        bounds=(0, 1),
        method="highs-ipm",
        options={"time_limit": 39},
    )
    if not result.success:
        raise SystemExit(str(result.message))
    print(f"numerical loss bound {loss.get((), 0) - result.fun:.12g}")
    y = [max(0, round(-m * MULTIPLIER_SCALE)) for m in result.ineqlin.marginals]
    return [(i, k) for i, k in enumerate(y) if k]


def verify(loss: Poly, rows: list[tuple[Poly, int]], y: list[tuple[int, int]]) -> None:
    seen = -1
    for i, k in y:
        if not seen < i < len(rows) or k <= 0:
            raise SystemExit("invalid dual index or multiplier")
        seen = i
    common = lcm(*(rows[i][1] for i, _ in y))
    den = common * MULTIPLIER_SCALE
    residual = lin((den, loss), *((k * (common // rows[i][1]), rows[i][0]) for i, k in y))
    bound = residual.get((), 0) + sum(max(0, c) for term, c in residual.items() if term)
    display = f"{float(Fraction(bound, den)):.12g}"
    if 225**2 * bound >= den:
        raise SystemExit(f"dual fails loss gate: {display} >= 1/225²")
    print(f"exact loss < 1/225² ({len(y)} nonnegative multipliers, bound ≈ {display})")


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--generate", action="store_true", help="propose an exact dual using SciPy")
    mode.add_argument("--mutate", action="store_true", help="erase lift rows; the dual must fail")
    args = parser.parse_args()
    check_majority()
    loss, rows = system(args.mutate)
    if args.generate:
        y = propose(loss, rows)
        verify(loss, rows, y)
        CERT.write_text("".join(f"{i} {k}\n" for i, k in y), encoding="ascii")
    else:
        y = []
        for line in CERT.read_text(encoding="ascii").splitlines():
            i, k = map(int, line.split())
            y.append((i, k))
        verify(loss, rows, y)


if __name__ == "__main__":
    main()
