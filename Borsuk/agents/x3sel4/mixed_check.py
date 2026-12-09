"""Exact scalar/graph checks for the mixed abstract control, not a geometric lift."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from itertools import combinations, permutations, product
from math import factorial
from sys import stdout

from chain_check import T2, TWO, I, L, O, Q

type Edge = tuple[int, int]
type Rows = tuple[tuple[int, ...], ...]
BEARINGS = ((0, 120, 240), (58, 178, 298), (5, 135, 202))
EDGES = frozenset((
    (0, 8), (1, 8), (2, 7), (3, 6), (3, 7), (3, 8), (4, 6), (5, 6), (5, 7), (5, 8),
))
STAR_ROWS = ((0, 120, 240), (43, 163, 283), (187, 311))
STAR_EDGES = frozenset(((0, 5), (0, 6), (1, 6), (1, 7), (2, 6), (2, 7), (3, 7), (4, 7)))
CHORD_ROWS = ((0, 120, 240), (56, 176, 296), (131, 256, 344))
CHORD_EDGES = frozenset((
    (0, 7), (1, 8), (2, 8), (3, 6), (3, 7), (3, 8), (4, 6), (4, 7), (4, 8), (5, 6),
))
PI = I(Q(333, 106).lo, Q(22, 7).hi)
TURN, NEAR, FIRST, PAST_MODERATE = 360, 60, 53, 96


def _require(ok: bool, msg: str) -> None:  # noqa: FBT001
    if not ok:
        raise ValueError(msg)


def _angle(a: int, b: int) -> int:
    d = (a-b) % TURN
    return min(d, TURN-d)


def _cos(half_degrees: int) -> I:
    x = Q(half_degrees, TURN)*PI
    xx = x.sq()
    power, acc = O, O
    for n in range(1, 11):
        power *= xx
        term = power/Q(factorial(2*n))
        acc = acc-term if n % 2 else acc+term
    err = ((power*xx)/Q(factorial(22))).hi
    return I(acc.lo-err, acc.hi+err)


def _gap_witness() -> None:
    r = Q(31, 100)
    p = (O-TWO*r)/(TWO*r.sqrt()*(r-L.sq()).sqrt())
    cp, sp = O-TWO*p.sq(), TWO*p*(O-p.sq()).sqrt()
    gaps = (255, 219, 246)  # half degrees: AB, BC, CA
    _require(sum(gaps) == 2*TURN, "gap sum")
    for g in gaps:
        _require(g < TURN and _cos(g).lo > (O-O/(TWO*r)).hi, "contact cap")
    for g, phi in ((219, 53), (246, 82)):
        row = (T2-TWO*r+TWO*L.sq()*_cos(2*phi))/(TWO*(r-L.sq()))
        envelope = _cos(g)*cp+_cos(180-g)*sp
        _require(row.hi < envelope.lo, "paired scalar envelope")


def _patterns(bearings: Rows) -> tuple[tuple[int, ...], ...]:
    local = tuple(
        sorted({
            tuple(p[(a-s) % TURN // 120] for a in group)
            for s in group
            for p in permutations((i, 3, 4))
        })
        for i, group in enumerate(bearings)
    )
    return tuple(a+b+c for a, b, c in product(*local))


def _extends(
    patterns: tuple[tuple[int, ...], ...], far: frozenset[Edge],
) -> tuple[int, ...] | None:
    return next((p for p in patterns if all(p[i] != p[j] for i, j in far)), None)


def _run(*, mutate: bool) -> None:
    rays = sum(BEARINGS, ())
    edges = EDGES-{(3, 6)} if mutate else EDGES
    near = {e for e in edges if _angle(rays[e[0]], rays[e[1]]) <= NEAR}
    _require(near == (set() if mutate else {(3, 6)}), "sole near edge")
    _require(min(_angle(rays[i], rays[j]) for i, j in edges) >= FIRST, "minimum angle")
    _require(_cos(2*PAST_MODERATE).hi < Q(-1, 11).lo, "star angle cutoff")
    for v in range(9):
        owners = {
            (j if i == v else i)//3 for i, j in edges
            if v in (i, j) and _angle(rays[i], rays[j]) < PAST_MODERATE
        }
        _require(len(owners) <= 1, "moderate star exclusion")
    for x, y, z in combinations(range(9), 3):
        _require(not {(x, y), (x, z), (y, z)} <= edges, "triangle-free")
    _gap_witness()
    _core(BEARINGS, edges)


def _core(bearings: Rows, edges: frozenset[Edge]) -> None:
    patterns = _patterns(bearings)
    _require(_extends(patterns, edges) is None, "core unexpectedly extends")
    _require(len({v for e in edges for v in e}) == len(patterns[0]), "isolated vertex")
    stdout.write(f"Abstract core blocks all {len(patterns)} owner fan tuples.\n")
    for e in sorted(edges):
        repair = _extends(patterns, edges-{e})
        _require(repair is not None, "edge not minimal")
        stdout.write(f"delete {e}: {repair}\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--mutate", action="store_true")
    mode.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    if args.controls:
        _core(STAR_ROWS, STAR_EDGES)
        _core(CHORD_ROWS, CHORD_EDGES)
    else:
        _run(mutate=args.mutate)
