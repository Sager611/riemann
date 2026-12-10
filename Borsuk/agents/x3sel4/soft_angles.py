"""Exact comparison and geometric cut replay for the distinct-leaf gate."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import combinations, permutations, product
from pathlib import Path
from sys import stdout

from forced_pole import BEARINGS, PERMS, SCALE, Problem, _away
from gap_caps import ALL, excludes
from gap_caps import verify as verify_caps
from middle_check import DEEP, _boxes
from mixed_check import Edge, _cos
from pysat.solvers import Glucose4
from swing_check import Cut
from swing_check import verifies as swing

N = len(BEARINGS)
SOFT = 6
DOMAINS = ((-60, 60), (-60, 60), (60, 300), (60, 300))
GAP_CUTS = (
    (180, 41, 180),
    (180, 52, 75),
    (82, 60, 74),
    (180, 60, 65),
    (180, 46, 84),
    (180, 50, 78),
    (180, 51, 76),
    (90, 52, 77),
    (86, 55, 77),
    (71, 55, 180),
    (68, 57, 180),
    (81, 60, 75),
    (82, 58, 76),
    (81, 59, 76),
    (80, 60, 76),
    (73, 60, 83),
    (65, 60, 180),
    (180, 47, 82),
    (180, 48, 81),
    (180, 53, 74),
    (180, 55, 71),
    (180, 58, 67),
    (180, 59, 66),
    (180, 57, 68),
    (180, 44, 87),
    (180, 54, 72),
    (180, 45, 86),
)
SWING_CUTS: tuple[Cut, ...] = (
    (60, 70, 120),
    (51, 84, 113),
    (56, 75, 120),
    (85, 75, 107),
    (90, 76, 101),
    (46, 90, 100),
    (90, 79, 100),
    (54, 78, 106),
    (72, 65, 119),
    (69, 61, 122),
    (81, 73, 110),
    (75, 67, 116),
    (88, 77, 104),
    (79, 70, 113),
)


def _long(q: Problem, e: Edge, limit: int) -> int:
    (i, a), (j, b) = (BEARINGS[k] for k in e)
    result = q.fresh()
    tests = tuple(
        q.both(q.le(j, i, k + 360 - limit + a - b), q.le(i, j, -k - limit + b - a))
        for k in (-360, 0, 360)
    )
    for test in tests:
        q.add(result, -test)
    q.add(-result, *tests)
    return result


def _edge(a: int, b: int) -> Edge:
    return (a, b) if a < b else (b, a)


def _pair_id(e: Edge) -> int:
    return e[0] // 3 + e[1] // 3 - 1


def _build(*, mutate: bool) -> tuple[Problem, dict[Edge, int]]:
    q = Problem()
    for i, (lo, hi) in enumerate(DOMAINS, 1):
        q.add(q.le(i, 0, hi))
        q.add(-q.le(i, 0, lo - 1))  # avoid the signed minimum's wrap under negation
        q.add(q.le(0, i, -lo))
    # The distinct leaves fit a half-open contact sector in the pole's opposite arc.
    for lit in (q.le(2, 3, -120), q.le(4, 2, 240), -q.le(3, 4, -120), -q.le(4, 3, 0)):
        q.add(lit)
    ids = {(i, j): q.fresh() for i, j in combinations(range(N), 2) if i // 3 != j // 3}
    soft = ((3, 2, 2),) if mutate else ((3, 2, 2), (2, 3, 3), (2, 3, 4))
    for a, b, c in product(*PERMS, soft):
        row = a + b + c
        q.add(*(lit for (i, j), lit in ids.items() if row[i] == row[j]))
    for i, j, k in combinations(range(N), 3):
        tri = ((i, j), (i, k), (j, k))
        if all(e in ids for e in tri):
            q.add(*(-ids[e] for e in tri))
    dirs = tuple(q.fresh() for _ in BEARINGS)
    risky = []
    for e, lit in ids.items():
        near = q.angle(e, 60)
        if _pair_id(e) == 1:
            risky.append(q.both(lit, near))
        else:
            q.add(-lit, -near)
        u, v = _away(e, dirs)
        turn = q.angle(e, 97)
        q.add(-lit, -turn, u)
        q.add(-lit, -turn, v)
        q.add(-lit, -q.angle(e, 122), u, v)
    q.add(*risky)
    return q, ids


def _chord_cuts(
    q: Problem,
    ids: dict[Edge, int],
    limit: tuple[int, int, int],
    *,
    pair: int | None = None,
    before: tuple[int, ...] = (),
) -> None:
    a, b, long = limit
    crossed = {e: _long(q, e, long) for e in ids if pair in (None, _pair_id(e))}
    for e, f in permutations(crossed, 2):
        i, j = e
        k, m = f
        if _pair_id(e) == _pair_id(f) and i != k and j != m:
            for g in ((i, m), (k, j)):
                q.add(
                    *before,
                    -ids[e],
                    -ids[f],
                    -q.angle(e, a),
                    -q.angle(f, b),
                    -crossed[g],
                )


def _group(q: Problem, ids: dict[Edge, int], pair: int, angle: int) -> int:
    aux = q.fresh()
    for e, lit in ids.items():
        if _pair_id(e) == pair:
            q.add(-lit, -q.angle(e, angle), aux)
    return aux


def _gap_cut(q: Problem, ids: dict[Edge, int], minima: tuple[int, ...]) -> None:
    q.add(*(-_group(q, ids, j, a) for j, a in enumerate(minima) if a != ALL))


def _swing_cut(q: Problem, ids: dict[Edge, int], cut: Cut) -> None:
    b, a, g = cut
    target = tuple(q.fresh() for _ in range(N))
    source = {(i, j): q.fresh() for i in range(N) for j in range(3) if i // 3 != j}
    for (i, j), lit in ids.items():
        for u, v in ((i, j), (j, i)):
            q.add(-lit, -q.angle((i, j), a), target[u])
            q.add(-lit, -q.angle((i, j), b), source[u, v // 3])
    for i, j in permutations(range(N), 2):
        if i // 3 != j // 3:
            e = _edge(i, j)
            q.add(-ids[e], -q.angle(e, g), -source[i, 3 - i // 3 - j // 3], -target[j])


def _cuts(q: Problem, ids: dict[Edge, int]) -> None:
    _chord_cuts(q, ids, (60, 90, 150))
    _chord_cuts(q, ids, (75, 75, 165))
    for e, f in combinations(ids, 2):
        i, j = e
        k, m = f
        wide = j < SOFT or SOFT in (j, m)
        if _pair_id(e) == _pair_id(f) and i != k and j != m and wide:
            q.add(-ids[e], -ids[f], -q.angle(e, 60), -q.angle(f, 60))
    for gaps in GAP_CUTS:
        if not excludes(gaps):
            msg = f"unverified common-radius gap cut: {gaps}"
            raise ValueError(msg)
        _gap_cut(q, ids, gaps)
    for cut in SWING_CUTS:
        if not swing(cut):
            msg = f"unverified swing cut: {cut}"
            raise ValueError(msg)
        _swing_cut(q, ids, cut)
    verify_caps(((68, 119),))
    cases = (((63, 78, 162), 109, (-_group(q, ids, 0, 68),)), ((76, 76, 164), None, ()))
    for limits, gap, hypotheses in cases:
        a, b, long = limits
        _boxes((_cos(2 * a), _cos(2 * b), _cos(2 * long)), DEEP, gap)
        _chord_cuts(q, ids, limits, pair=1, before=hypotheses)


def _run(*, cnf: Path | None, mutate: bool) -> None:
    q, ids = _build(mutate=mutate)
    _cuts(q, ids)
    with Glucose4(bootstrap_with=q.cnf) as sat:
        if sat.solve():
            model = sat.get_model()
            if model is None:
                msg = "missing Boolean model"
                raise ValueError(msg)
            s = set(model)
            values = q.coordinates(s)
            if any(
                not lo * SCALE <= v <= hi * SCALE
                for v, (lo, hi) in zip(values[1:], DOMAINS, strict=True)
            ):
                msg = f"signed domain error: {values}"
                raise ValueError(msg)
            far = tuple(e for e, k in ids.items() if k in s)
            msg = f"abstract survivor {values=} (fifth degrees), {far=}"
            raise ValueError(msg)
    if mutate:
        msg = "mutation must leave an abstract survivor"
        raise ValueError(msg)
    stdout.write(
        f"UNSAT: {len(GAP_CUTS)} gap cuts, {len(SWING_CUTS)} swing cuts, 2 pair cuts; "
        f"{q.nvars} variables, {len(q.cnf)} clauses.\n",

    )
    if cnf is not None:
        rows = (" ".join(map(str, c)) + " 0\n" for c in q.cnf)
        cnf.write_text(
            f"p cnf {q.nvars} {len(q.cnf)}\n" + "".join(rows),
            encoding="ascii",
        )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    modes = p.add_mutually_exclusive_group()
    modes.add_argument("--cnf", type=Path)
    modes.add_argument("--mutate", action="store_true")
    args = p.parse_args()
    _run(cnf=args.cnf, mutate=args.mutate)
