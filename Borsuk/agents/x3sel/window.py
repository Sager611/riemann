"""Exact two-order gap test for the loan-free band; no trigonometry."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from collections.abc import Iterable, Iterator
from fractions import Fraction as Q
from functools import cmp_to_key
from itertools import pairwise, product
from sys import stdout

from fans import Direction, require
from fork import fork, no_window
from packed import cmp, options, ray, touches, turn, wedge
from skew import certify
from stars import stars
from third import Instance

UNIT = (1, 0)
L = turn(UNIT, 2)
PAIR = turn(UNIT, 4)
MAX_CORE, MAX_WINDOWS, SPARSE_TAGS = 5, 2, 3
type Arc = tuple[Direction, Direction]  # (lo, hi]; disallow equal endpoints


def rel(start: Direction, end: Direction) -> Direction:
    """Relative ray conj(start)*end in the Eisenstein basis."""
    a, b = start
    c, d = end
    return ray((a - b) * c + b * d, a * d - b * c)


def gaps(rays: Iterable[Direction]) -> Iterator[Arc]:
    """Successive cyclic gaps; a one-ray input has a full-turn gap."""
    cuts = sorted(set(rays), key=cmp_to_key(cmp))
    if cuts:
        yield from pairwise([*cuts, cuts[0]])


def windows(tags: frozenset[Direction]) -> tuple[Arc, ...] | None:
    """None is the full circle; () is infeasible. Each nonempty gap is >120°."""
    if not tags:
        return None
    return tuple(
        (a, turn(b, -2)) for a, b in gaps(tags) if a == b or cmp(rel(a, b), L) > 0
    )


def span(tags: frozenset[Direction]) -> Direction:
    """Ray at the angle of the smallest closed containing arc in [0, 2π)."""
    return min((rel(b, a) for a, b in gaps(tags)), default=UNIT, key=cmp_to_key(cmp))


def span_ok(a: frozenset[Direction], b: frozenset[Direction]) -> bool:
    """Whether the sum of two minimal spans is strictly less than 240°."""
    u, v = span(a), span(b)
    return cmp(u, PAIR) < 0 and cmp(v, rel(u, PAIR)) < 0


def merge(
    a: frozenset[Direction], b: frozenset[Direction], k: int,
) -> frozenset[Direction]:
    """Place reserve 4 at a shift of k*60° from reserve 3."""
    return a | {turn(x, -k) for x in b}


def core(tags: frozenset[Direction]) -> frozenset[Direction]:
    """Return ≤5 endpoint rays certifying one failed order."""
    require(windows(tags) == (), "not a cover")
    keep = tags
    for v in sorted(tags):
        if windows(keep - {v}) == ():
            keep -= {v}
    require(len(keep) <= MAX_CORE and windows(keep) == (), "cover core")
    require(all(windows(keep - {v}) != () for v in keep), "inclusion-minimal cover")
    return keep


def _direct(a: frozenset[Direction], b: frozenset[Direction], k: int) -> bool:
    starts = {turn(x, j) for x in a | b for j in (0, 2, 4)} or {UNIT}
    for s in starts:
        u, v, w = turn(s, 2), turn(s, k), turn(s, k + 2)
        if not any(wedge(x, s, u) for x in a) and not any(wedge(y, v, w) for y in b):
            return True
    return False


def _test(a: frozenset[Direction], b: frozenset[Direction]) -> bool:
    ok = False
    for k in (2, 4):
        c = merge(a, b, k)
        ws = windows(c)
        require(ws is None or len(ws) <= MAX_WINDOWS, "window count")
        require((ws != ()) == _direct(a, b, k), "independent determinant wedge census")
        if ws == ():
            core(c)
        ok |= ws != ()
    require(not span_ok(a, b) or ok, "span-sum sufficient")
    if len(a) + len(b) <= SPARSE_TAGS and a and b:
        require(ok, "three tags across both reserves never kill both orders")
    return ok


def _blockers(ins: Instance, mask: int) -> frozenset[Direction]:
    return frozenset(ray(*ins.points[i][2:]) for i in ins.ids(0) if ins.adj[i] & mask)


def _compare(ins: Instance) -> tuple[int, int, int]:
    _, opts = options(ins.points, ins.owners, ins.adj)
    pairs = viable = narrow = 0
    for f, g in product(opts[1], opts[2]):
        if touches(f.r3, g.r3, ins.adj) or touches(f.r4, g.r4, ins.adj):
            continue
        u, v = f.r3 | g.r3, f.r4 | g.r4
        a, b = _blockers(ins, u), _blockers(ins, v)
        result = _test(a, b)
        require(
            result
            == any(
                not (touches(u, h.r3, ins.adj) or touches(v, h.r4, ins.adj))
                for h in opts[0]
            ),
            "all-fans cross-check",
        )
        pairs += 1
        viable += result
        narrow += span_ok(a, b)
    return pairs, viable, narrow


def _sharp() -> None:
    pts = fork(phi=Q(1), centre_u=Q(268, 1000))
    ins, r = certify(pts, gram_den=1)
    require(ins.edges == {(a, b) for a in (0, 1) for b in (2, 3)}, "tight fork edges")
    require(ins.owners == (2, 1, 0, 0), "tight fork owners")
    require(no_window(ins, range(4)), "strictly closed seam cannot be used")
    a, b = _blockers(ins, 1), _blockers(ins, 2)
    require(a == b and span(a) == L, "exactly 240° total span")
    require(not _test(a, b), "span bound sharp")
    for i in range(4):
        sub, _ = certify(pts[: 3 + i] + pts[4 + i :], gram_den=1)
        require(
            not no_window(sub, tuple(j for j in range(4) if j != i)), "tight deletion",
        )
    deleted = tuple(tuple(sorted(set(range(5)) - a)) for a in ins.lists)
    stdout.write(
        f"Tied fork: r={r}, deletions={deleted}, pairs/pass/span={_compare(ins)}\n",
    )


def _main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mutate", action="store_true", help="run the tight boundary repairs",
    )
    if parser.parse_args().mutate:
        _sharp()
        return
    # 4^6 assignments: each direction can be absent, A only, B only, or both.
    axes = tuple(turn(UNIT, i) for i in range(6))
    for tags in product(range(4), repeat=len(axes)):
        a, b = (
            frozenset(x for x, bit in zip(axes, tags, strict=True) if bit & m)
            for m in (1, 2)
        )
        _test(a, b)
    # Irredundant ordered five-ray cover: equal spacing is not needed.
    cover = frozenset(((1, 0), (4, 5), (-2, 3), (-5, -3), (-1, -5)))
    require(len(core(cover)) == MAX_CORE, "five-ray bound sharp")
    for pts in (stars(), fork()):
        ins, r = certify(pts, gram_den=1)
        stdout.write(f"r={r}, pairs/pass/span={_compare(ins)}\n")


if __name__ == "__main__":
    _main()
