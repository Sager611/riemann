"""Middle-owner check and exact fixed-pair obstruction at the endpoint."""
# ruff: noqa: INP001
from dataclasses import dataclass
from itertools import product
from sys import stdout

from fans import Edge, Pattern, Point, _far, geometry, graph, require
from loans import Fan, bits, loan_signs, neighbours
from packed import Triple, colours, halffans, options, touches

Q = 99_950_000
H = 10_000
# X,Y use owner 2. (C0,R0,C1,R1) are two boundary twins per fixed owner.
PATCH: tuple[Point, ...] = (
    (-H, -H, Q, 0),
    (-H, -H, H, Q),
    (H, 0, -Q + H, -Q),
    (H, 0, -Q - H, -Q),
    (0, H, -Q + H, -Q),
    (0, H, -Q - H, -Q),
)


@dataclass(frozen=True)
class Instance:
    """Exact threshold instance with fixed exterior colour deletions."""

    points: tuple[Point, ...]
    edges: set[Edge]
    owners: Pattern
    adj: Pattern
    lists: tuple[frozenset[int], ...]

    @classmethod
    def from_points(cls, points: tuple[Point, ...]) -> "Instance":
        """Recompute rather than inherit lists on every mutation."""
        own, ls = geometry(points)
        edges = graph(points)
        return cls(points, edges, own, neighbours(edges, len(points)), ls)

    def ids(self, owner: int) -> tuple[int, ...]:
        """Return indices in that fixed owner class."""
        return tuple(i for i, k in enumerate(self.owners) if k == owner)


@dataclass(frozen=True)
class Middle:
    """Prune and complete through owner 2, with no 0-1 active edge."""

    ins: Instance
    f0: Fan
    f1: Fan
    alt0: int
    alt1: int
    absent2: int
    can0: int
    can1: int

    @classmethod
    def fix(cls, ins: Instance, pair: tuple[Fan, Fan]) -> "Middle":
        """Constant masks with the first two halves fixed."""
        f0, f1 = pair
        require(not touches(f0.active, f1.active, ins.adj), "0-1 active edge")
        return cls(ins, f0, f1, *_constant_masks(ins, pair))

    def solve(self, f2: Fan) -> int | None:
        """Least 0 signs, greatest 1 signs; remaining choices are independent."""
        adj = self.ins.adj
        forbidden2 = self.absent2 | sum(1 << x for x in bits(
            self.f0.active | self.f1.active) if adj[x] & f2.fixed)
        a0 = self.f0.active & forbidden2  # Forced onto colour 1.
        a1 = self.f1.active & forbidden2  # Forced onto colour 0.
        if (a0 & ~self.alt0) or (a1 & ~self.alt1):
            return None
        plus = a0 | (self.f1.active ^ a1)
        for z in bits(f2.active):
            if self.can0 & (1 << z) and not adj[z] & a1:
                plus |= 1 << z
            elif not self.can1 & (1 << z) or adj[z] & a0:
                return None
        return plus


def _constant_masks(
    ins: Instance, pair: tuple[Fan, Fan],
) -> tuple[int, int, int, int, int]:
    def allow(mask: int, c: int, fixed: int = 0) -> int:
        return sum(1 << i for i in bits(mask)
                   if c in ins.lists[i] and not ins.adj[i] & fixed)

    f0, f1 = pair
    local2 = sum(1 << i for i in ins.ids(2))
    a0, a1 = f0.active, f1.active
    return (allow(a0, 1, f1.fixed), allow(a1, 0, f0.fixed),
            (a0 | a1) ^ allow(a0 | a1, 2),
            allow(local2, 0, f0.fixed), allow(local2, 1, f1.fixed))


def _check_colouring(ins: Instance, fs: Triple, plus: int) -> None:
    cs = colours(fs, ins.owners, plus)
    require(all(c in li for c, li in zip(cs, ins.lists, strict=True)), "actual list")
    require(all(cs[i] != cs[j] for i, j in ins.edges), "colouring")


def _swap(f: Fan) -> Fan:
    return Fan(f.r4, f.r3, f.fixed, f.active)


def _prescribed(ins: Instance) -> tuple[Fan, Fan]:
    f0 = next(halffans(ins.points, ins.ids(0), ins.adj, (-1, -1), 0))
    f1 = next(halffans(ins.points, ins.ids(1), ins.adj, (-1, -1), 0))
    require(not f0.active and not f1.active, "first two fixed")
    return _swap(f0), f1


def _orders(ins: Instance) -> tuple[tuple[Fan, Fan], ...]:
    f0, f1 = _prescribed(ins)
    return tuple((a, b) for a, b in product((f0, _swap(f0)), (f1, _swap(f1)))
                 if not touches(a.r3, b.r3, ins.adj)
                 and not touches(a.r4, b.r4, ins.adj))


def _profile(ins: Instance, pair: tuple[Fan, Fan]) -> tuple[int, int]:
    mid = Middle.fix(ins, pair)
    _, opts = options(ins.points, ins.owners, ins.adj)
    reserves = wins = 0
    r3, r4 = pair[0].r3 | pair[1].r3, pair[0].r4 | pair[1].r4
    for f2 in opts[2]:
        if touches(f2.r3, r3, ins.adj) or touches(f2.r4, r4, ins.adj):
            continue
        reserves += 1
        fs = (*pair, f2)
        got = mid.solve(f2)
        want = loan_signs(fs, ins.owners, ins.adj, ins.lists)
        require((got is None) == (want is None), "signed reachability replay")
        if got is not None:
            _check_colouring(ins, fs, got)
            wins += 1
    return reserves, wins


def _unfrozen_control(ins: Instance) -> None:
    # Shared 30° start separates Y, the four blockers, and X.
    f0, f1, f2 = (next(halffans(ins.points, ins.ids(k), ins.adj, (2, 1), 0))
                  for k in range(3))
    _check_colouring(ins, (f0, f1, f2), 0)


def parity_points() -> tuple[Point, ...]:
    """Rebuild the stronger fixed-sector witness."""
    r0, r1 = (H, 0, -Q - 2*H, -Q + 2*H), (0, H, -Q - H, -Q + H)

    def edge_point(t: int) -> Point:
        return H, 0, -H, t

    lo, hi = 99_000_000, Q
    require(not _far(edge_point(lo), r1) and _far(edge_point(hi), r1), "bracket")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _far(edge_point(mid), r1):
            hi = mid
        else:
            lo = mid
    return (*PATCH[:3], r0, PATCH[4], r1, edge_point(hi))


def _parity_control() -> None:
    points = parity_points()
    ins = Instance.from_points(points)
    require(ins.owners == (2, 2, 0, 0, 1, 1, 0), "parity owners")
    require(all(li == set(range(5)) for li in ins.lists), "parity actual lists")
    expected = {(0, 1)} | set(product((0, 1), range(2, 6)))
    expected |= {(i, 6) for i in (0, 2, 4, 5)}
    require(ins.edges == expected, "parity and pin edges")
    f0, f1 = _prescribed(ins)
    require((f0, f1) == (Fan(72, 0, 4, 0), Fan(0, 32, 16, 0)), "parity masks")
    out = sorted(_profile(ins, p) for p in _orders(ins))
    require(out == [(2, 0), (2, 0)], "both compatible reserve orders fail")
    for i in range(len(points)):
        trial = Instance.from_points(points[:i] + points[i + 1:])
        require(any(_profile(trial, p)[1] for p in _orders(trial)), "parity deletion")
    _unfrozen_control(ins)
    stdout.write(f"10 points: E={points[-1]}, neighbours={list(bits(ins.adj[6]))}; "
                 "both orders fail, every patch deletion repairs\n")


def _main() -> None:
    ins = Instance.from_points(PATCH)
    require(ins.owners == (2, 2, 0, 0, 1, 1), "strict owners")
    gap_edges = {(0, 1)} | set(product((0, 1), range(2, 6)))
    require(ins.edges == gap_edges, "triangle blowup edges")
    require(all(li == set(range(5)) for li in ins.lists), "no actual deletions")
    pair = _prescribed(ins)
    require(pair == (Fan(8, 0, 4, 0), Fan(0, 32, 16, 0)), "intended masks")
    require(_profile(ins, pair) == (2, 0), "both reserve-legal halves fail")
    require(_profile(ins, (_swap(pair[0]), pair[1]))[1] > 0, "one first swap repairs")
    for i in range(len(PATCH)):
        trial = Instance.from_points(PATCH[:i] + PATCH[i + 1:])
        require(_profile(trial, _prescribed(trial))[1] > 0, "patch deletion repairs")
    _unfrozen_control(ins)
    stdout.write("9 points: fixed compatible pair, two reserve-legal masks, "
                 "zero loans; all six patch deletions and changing fans repair\n")
    _parity_control()


if __name__ == "__main__":
    _main()
