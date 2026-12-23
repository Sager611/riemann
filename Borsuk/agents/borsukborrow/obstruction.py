"""Exact geometry and unpinned exhaustive Q10 search, standard library only."""

# ruff: noqa: D103, INP001, T201
from collections.abc import Callable
from dataclasses import dataclass
from fractions import Fraction as F  # noqa: N817
from itertools import combinations, product
from typing import NamedTuple, NoReturn

type P2 = tuple[F, F]
type Row = tuple[int, int]
type Marks = tuple[int, ...]

DIAM = F(3)
CORE_B = F(3, 4)
FULL_B = F(9, 4)
Q = 3
N_TYPED, N_CORE = 9, 12
CORE_EDGE_COUNT = 30  # exterior: 18 grid, 9 ports, 3 borrowers.


@dataclass(frozen=True)
class Q6:
    """a + b√6."""

    a: F
    b: F = F(0)

    def __add__(self, other: "Q6") -> "Q6":
        """Add coefficients."""
        return Q6(self.a + other.a, self.b + other.b)

    def __sub__(self, other: "Q6") -> "Q6":
        """Subtract coefficients."""
        return Q6(self.a - other.a, self.b - other.b)

    def __mul__(self, other: "Q6") -> "Q6":
        """Multiply using (√6)²=6."""
        a, b, c, d = self.a, self.b, other.a, other.b
        return Q6(a * c + 6 * b * d, a * d + b * c)

    def scale(self, k: F) -> "Q6":
        """Rational scaling."""
        return Q6(k * self.a, k * self.b)


class Square(NamedTuple):
    """a + b√6 + c√77; certify strict inequalities by rational enclosures."""

    a: F
    b: F = F(0)
    c: F = F(0)

    def test(self, rhs: F) -> int:
        """Return sign of self minus rhs, or reject an inconclusive interval."""
        a, b, c = self
        if b == c == 0:
            return (a > rhs) - (a < rhs)
        lo, hi = a - rhs, a - rhs
        for x, (lower, upper) in zip((b, c), RADICALS, strict=True):
            lo += min(x * lower, x * upper)
            hi += max(x * lower, x * upper)
        require(hi < 0 or lo > 0, "inconclusive radical interval")
        return 1 if lo > 0 else -1


RADICALS = (
    (F(2449489, 10**6), F(2449490, 10**6)),
    (F(8774964, 10**6), F(8774965, 10**6)),
)
BASIS: tuple[P2, ...] = ((F(1), F(0)), (F(0), F(1)), (F(-1), F(-1)))
ZERO: P2 = F(0), F(0)


@dataclass(frozen=True)
class Point:
    """Two contact and two center coordinates, plus two collinear W coordinates."""

    p: P2
    m: tuple[Q6, Q6]
    w: P2 = ZERO


def fail(what: str) -> NoReturn:
    raise SystemExit(what)


def require(ok: bool, what: str) -> None:  # noqa: FBT001
    if not ok:
        fail(what)


def point(p: P2, m: P2, w: P2 = ZERO) -> Point:
    return Point(p, (Q6(m[0]), Q6(m[1])), w)


def norm2(x: Point, y: Point) -> Square:
    p, q = x.p[0] - y.p[0], x.p[1] - y.p[1]
    r, s = x.m[0] - y.m[0], x.m[1] - y.m[1]
    u, v = x.w[0] - y.w[0], x.w[1] - y.w[1]
    t = (r * r - r * s + s * s).scale(F(3, 4))
    return Square(
        p * p - p * q + q * q + t.a + F(33, 64) * u * u + F(7, 12) * v * v,
        t.b,
        u * v / 8,
    )


def borrower(i: int) -> Point:
    x, y = BASIS[i], BASIS[(i + 1) % 3]
    first, second = Q6(F(-2, 3), F(2, 9)), Q6(F(0), F(4, 9))
    return Point(
        ZERO,
        (
            first.scale(x[0]) + second.scale(y[0]),
            first.scale(x[1]) + second.scale(y[1]),
        ),
    )


def mate(x: Point, i: int) -> Point:
    a, b = BASIS[i]
    return Point(
        (-a - x.p[0], -b - x.p[1]),
        (x.m[0].scale(F(-1)), x.m[1].scale(F(-1))),
        (-x.w[0], -x.w[1]),
    )


X = point((F(-3, 4), F(-1, 2)), (F(1, 4), F(0)), (F(1), F(0)))
Y = point((F(-1, 3), F(-2, 3)), (F(0), F(1, 3)), (F(0), F(-1)))
CORE = (
    *(point((-p / 2, -q / 2), m) for m, (p, q) in product(BASIS, repeat=2)),
    *(borrower(i) for i in range(3)),
)
C = tuple(point(p, ZERO) for p in BASIS)
EXT = (*CORE, X, Y)
OLD = (*tuple(i for i in range(3) for _ in range(3)), 1, 2, 0, 0, 1)


def geometry(ext: tuple[Point, ...]) -> dict[Row, Square]:
    points = (*ext, *C)
    sq = {
        (i, j): norm2(points[i], points[j])
        for i, j in combinations(range(len(points)), 2)
    }
    require(
        all(norm2(x, point(ZERO, ZERO)) == Square(F(1)) for x in points), "unit norms",
    )
    require(
        all(d.test(F(0)) > 0 and d.test(DIAM) <= 0 for d in sq.values()),
        "diameter or coincident sites",
    )
    return sq


def dlookup(sq: dict[Row, Square], i: int, j: int) -> Square:
    return sq[min(i, j), max(i, j)]


def old_audit(ext: tuple[Point, ...], old: Marks, threshold: F) -> None:
    require(len(old) == len(ext) and all(m in range(3) for m in old), "old row length")
    require(
        all(
            norm2(ext[i], ext[j]).test(threshold) <= 0
            for i, j in combinations(range(len(ext)), 2)
            if old[i] == old[j]
        ),
        "old witness distances",
    )


def audit_defects() -> None:
    xm, ym = mate(X, 0), mate(Y, 1)
    require(norm2(X, Y) == Square(F(25, 16), c=F(1, 8)), "actual pair")
    require(norm2(xm, Y) == Square(F(39, 16), c=F(-1, 8)), "first unilateral pair")
    require(norm2(X, ym) == Square(F(35, 16), c=F(-1, 8)), "second unilateral pair")
    incompatible = norm2(xm, ym)
    require(
        incompatible == Square(F(45, 16), c=F(1, 8)) and incompatible.test(DIAM) > 0,
        "bilateral defect",
    )
    geometry((*EXT, xm))
    geometry((*EXT, ym))


def audit_core() -> None:
    sq = geometry(CORE)
    hits = {
        (i, j)
        for i, j in combinations(range(N_TYPED), 2)
        if i // 3 != j // 3 and i % 3 != j % 3
    }
    hits.update((i, N_TYPED + i // 3) for i in range(N_TYPED))
    hits.update(combinations(range(N_TYPED, N_CORE), 2))
    require(len(hits) == CORE_EDGE_COUNT, "expected core edge count")
    hits.update((i, N_CORE + i % 3) for i in range(N_TYPED))
    hits.update(combinations(range(N_CORE, N_CORE + 3), 2))
    require(
        hits == {ij for ij, s in sq.items() if s == Square(DIAM)},
        "core conflict graph",
    )


def audit_asymmetry() -> None:
    points = (*EXT, *C)
    marks = (0,) * len(EXT) + (1,) * len(C)
    while True:
        keys = tuple(
            (t, tuple(sorted(
                (norm2(x, y), s) for y, s in zip(points, marks, strict=True)
            )))
            for x, t in zip(points, marks, strict=True)
        )
        ranks = {key: i for i, key in enumerate(sorted(set(keys)))}
        if len(ranks) == len(points):
            return
        require(len(ranks) > len(set(marks)), "distance refinement not discrete")
        marks = tuple(ranks[key] for key in keys)


def solve(
    ds: tuple[tuple[Row, ...], ...],
    adj: tuple[frozenset[int], ...],
    separate: Callable[[Row, Row], bool],
) -> tuple[tuple[Row, ...] | None, int]:
    """One vertex at a time; filter only neighbors of that vertex."""
    nodes = 0

    def visit(
        d: tuple[tuple[Row, ...], ...], picked: dict[int, Row],
    ) -> tuple[Row, ...] | None:
        nonlocal nodes
        nodes += 1
        remaining = set(range(len(d))) - picked.keys()
        if not remaining:
            return tuple(picked[i] for i in range(len(d)))
        u = min(remaining, key=lambda v: (len(d[v]), -len(adj[v] & remaining), v))
        for row in d[u]:
            nxt = tuple(
                tuple(t for t in a if separate(row, t)) if i in adj[u] else a
                for i, a in enumerate(d)
            )
            if all(nxt[v] for v in remaining - {u}):
                found = visit(nxt, picked | {u: row})
                if found is not None:
                    return found
        return None

    return visit(ds, {}), nodes


def old(board: tuple[Point, ...], b: F) -> int:
    sq = geometry(board)
    n = len(board)
    adj = tuple(
        frozenset(j for j in range(n) if i != j and dlookup(sq, i, j).test(b) > 0)
        for i in range(n)
    )
    rows = tuple((r, Q) for r in range(3))
    sol, nodes = solve((rows,) * n, adj, lambda x, y: x[0] != y[0])
    if sol is None:
        fail("independent old search unexpectedly UNSAT")
    old_audit(board, tuple(r for r, _ in sol), b)
    return nodes


def fresh(
    board: tuple[Point, ...],
    *,
    joint: bool,
    n_labels: int = 4,
) -> tuple[tuple[Row, ...] | None, int]:
    sq = geometry(board)
    n = len(board)
    adj = tuple(
        frozenset(j for j in range(n) if i != j and dlookup(sq, i, j) == Square(DIAM))
        for i in range(n)
    )
    rows = (
        ((0, Q), *tuple(product((1, 2), range(3))))
        if joint
        else tuple((0, a) for a in range(n_labels))
    )
    ds = tuple(
        tuple(
            (r, a) for r, a in rows if a >= Q or dlookup(sq, i, n + a) != Square(DIAM)
        )
        for i in range(n)
    )
    sol, nodes = solve(
        ds, adj, lambda x, y: x[1] != y[1] and (not joint or x[0] != y[0]),
    )
    if sol is not None:
        require(all(v in ds[i] for i, v in enumerate(sol)), "fresh contact / reserve")
        require(
            all(
                sol[i][1] != sol[j][1] and (not joint or sol[i][0] != sol[j][0])
                for i, j in combinations(range(n), 2)
                if j in adj[i]
            ),
            "fresh edge",
        )
    return sol, nodes


def main() -> None:
    require(
        all(
            lo * lo < k < hi * hi for (lo, hi), k in zip(RADICALS, (6, 77), strict=True)
        ),
        "radical enclosure",
    )
    audit_core()
    audit_defects()
    audit_asymmetry()
    for ext, b in ((CORE, CORE_B), (EXT, FULL_B)):
        old_audit(ext, OLD[: len(ext)], b)
        old_nodes = old(ext, b)
        model, nodes = fresh(ext, joint=True)
        require(model is None, "joint search unexpectedly SAT")
        four, four_nodes = fresh(ext, joint=False)
        five, _ = fresh(ext, joint=False, n_labels=5)
        require(four is None and five is not None, "new-only chromatic number")
        print(
            f"{len(ext) + 3} sites: old SAT at {b} ({old_nodes} nodes); joint UNSAT "
            f"({nodes} nodes); new-only four UNSAT ({four_nodes} nodes), five SAT",
        )
    for i in range(N_TYPED, N_CORE):
        control = CORE[:i] + CORE[i + 1 :]
        require(fresh(control, joint=True)[0] is not None, "borrower deletion control")
    print("rigid extension; each unilateral mate legal; simultaneous pair >3")
    print("all three actual one-borrower deletions: joint SAT")


if __name__ == "__main__":
    main()
