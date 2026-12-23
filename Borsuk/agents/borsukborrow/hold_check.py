"""Standalone exact replay of the 72-site two-port witness and its quotient."""

# ruff: noqa: D103, INP001, T201
from dataclasses import dataclass
from fractions import Fraction as F  # noqa: N817
from itertools import combinations, permutations, product
from sys import argv

type Vec = tuple[F, F, F]
type Point = tuple[F, F, Vec]
type Pair = tuple[int, int]
type Edge = tuple[int, int, int]
type Row = tuple[Pair, Pair]
type Marks = tuple[int, ...]

Q = 3
DIAM = 3
BOUND = F(DIAM) - F(4, 10**16)
N_POLES, N_BASE = 68, 71
BASE_EDGES, FULL_EDGES = 139, 141
Z_CONTACT_BOUND = 2
OLD = tuple(permutations(range(3), 2))
CORE: tuple[Edge, ...] = (
    (4, 8, 1), (4, 11, 1), (4, 14, 1), (4, 17, 1),
    (5, 8, -1), (5, 11, 1), (5, 14, -1), (5, 17, 1),
    (8, 14, 1), (8, 16, 1), (8, 17, -1),
    (10, 14, 1), (10, 16, 1), (10, 17, 1),
    (11, 14, -1), (11, 16, 1), (11, 17, 1),
)
PORTS = frozenset((21, 58))
ZERO: Vec = F(0), F(0), F(0)
CONTACTS: tuple[Point, ...] = (
    (F(1), F(0), ZERO), (F(0), F(1), ZERO), (F(-1), F(-1), ZERO),
)
SEEDS: tuple[Vec, ...] = (
    (F(1), F(1), F(0)), (F(1), F(0), F(1)), (F(0), F(1), F(1)),
)


def require(valid: bool, message: str) -> None:  # noqa: FBT001
    if not valid:
        raise SystemExit(message)


def affine(x: Vec, s: F, y: Vec) -> Vec:
    return x[0] + s*y[0], x[1] + s*y[1], x[2] + s*y[2]


def dot(x: Vec, y: Vec) -> F:
    return sum((a*b for a, b in zip(x, y, strict=True)), F(0))


def wedge(x: Vec, y: Vec) -> Vec:
    a, b, c = x
    d, e, f = y
    return b*f-c*e, c*d-a*f, a*e-b*d


def rotate(x: Vec, axis: Vec) -> Vec:
    """Rodrigues in half-angle coordinates; no square roots."""
    d = dot(axis, axis)
    return affine(affine(ZERO, (1-d)/(1+d), x), 2/(1+d),
                  affine(wedge(axis, x), dot(axis, x), axis))


def shift(x: Vec, k: int) -> Vec:
    return x[k], x[(k+1) % 3], x[(k+2) % 3]


def separates(a: Pair, b: Pair, sign: int) -> bool:
    flip = int(sign == 1)
    return a[0] != b[flip] and a[1] != b[1-flip]


def component(u: int, v: int, sign: int) -> tuple[Point, ...]:
    i, r = divmod(u, 6)
    j, q = divmod(v, 6)
    # Ranking by the forbidden old comparison (opposite of the hit comparison).
    m = sum((a, b) <= (r, q) and not separates(OLD[a], OLD[b], -sign)
            for a, b in product(range(6), repeat=2))
    forward = (i+1) % 3 == j
    k = i if forward else j
    if sign == 1:
        x, y = SEEDS[i], SEEDS[j]
        w = shift((F(0), F(1), F(-1)), k)
    else:
        x, y = SEEDS[k], shift((F(1, 3), F(-4, 3), F(1, 3)), k)
        w = shift((F(-31, 3), F(-16, 3), F(3)), k)
    axis = affine(ZERO, F(1, 200_000), w)
    x, y = rotate(x, axis), rotate(y, axis)
    axis = affine(ZERO, F(m, 10**8), affine(x, F(-sign), y))
    x, y = rotate(x, axis), rotate(y, axis)
    if sign == -1 and not forward:
        x, y = y, x
    return tuple(
        (-CONTACTS[t][0]/2, -CONTACTS[t][1]/2, affine(ZERO, F(s), p))
        for t, p in ((i, x), (j, y)) for s in (1, -1)
    )


def square(a: Point, b: Point) -> F:
    p, q = a[0]-b[0], a[1]-b[1]
    u = affine(a[2], F(-1), b[2])
    return p*p-p*q+q*q+F(3, 8)*dot(u, u)


@dataclass(frozen=True)
class Fixture:
    """Exact base geometry and its derived conflict graph."""

    points: tuple[Point, ...]
    types: Marks
    old: Marks
    hits: frozenset[Pair]
    squares: dict[Pair, F]


def build() -> Fixture:
    exterior = tuple(p for edge in CORE for p in component(*edge))
    types = tuple(u//6 for a, b, _ in CORE for u in (a, a, b, b))
    old = tuple(m for a, b, _ in CORE for u in (a, b) for m in OLD[u % 6])
    points = (*exterior, *CONTACTS)
    require(all(square(p, (F(0), F(0), ZERO)) == 1 for p in points), "nonunit base")
    squares = {
        (i, j): square(points[i], points[j])
        for i, j in combinations(range(N_BASE), 2)
    }
    expected = {
        (4*k+i, 4*k+j)
        for k, (_, _, sign) in enumerate(CORE)
        for i, j in ((0, 1), (2, 3), (0, 2+int(sign == 1)), (1, 3-int(sign == 1)))
    }
    expected.update((i, N_POLES+t) for i, t in enumerate(types))
    expected.update(combinations(range(N_POLES, N_BASE), 2))
    require(all(
        d == DIAM if ij in expected else 0 < d <= BOUND
        for ij, d in squares.items()
    ), "base distances or cutoff")
    require(len(expected) == BASE_EDGES, "base edge count")
    require(all(old[i] != old[j] for i, j in expected if j < N_POLES), "base old cover")
    for port, alias in ((21, 17), (58, 10)):
        require(
            (types[port], old[port], port % 2) == (types[alias], old[alias], alias % 2),
            "port alias",
        )
        require(old[port] == 1, "port old row")
    return Fixture(points, types, old, frozenset(expected), squares)


def support(fixture: Fixture, mutation: str) -> frozenset[int]:
    """Audit z analytically with rational comparisons, not a floating root."""
    u, v = (fixture.points[k][2] for k in sorted(PORTS))
    w = affine(u, F(-1), v)
    seed = -F(1), -F(1), F(0)
    n = affine(seed, -dot(seed, w)/dot(w, w), w)
    if mutation == "drop-port":
        n = affine(n, F(1, 10**8), w)
    ds = tuple(dot(n, p[2]) for p in fixture.points[:N_POLES])
    m, h = max(ds), dot(n, n)
    hits = frozenset(k for k, d in enumerate(ds) if d == m)

    def poly(s: F) -> F:
        return h*s*s + 2*m*s - F(16, 3)

    require(h > 0 and m > 0, "support polynomial not increasing")
    require(poly(F(1, 2)) < 0 and poly(F(4, 3)/m) < 0, "support radius")
    # s is the unique positive root, s>1/2 and ||z||^2=2-3sm/4<1.
    require(all(F(3, 8)*(m-d) >= DIAM-BOUND for d in ds if d != m),
            "support nonhit cutoff")
    require(hits == PORTS, "support signature")
    return hits


def component_rows(
    fixture: Fixture, k: int, label: int, ports: frozenset[int],
) -> tuple[Marks, ...]:
    ids = range(k, k+4)
    lists = tuple(
        tuple(
            a for a in range(4)
            if a != fixture.types[i] and (a == Q) == (fixture.old[i] == 0)
            and (i not in ports or a != label)
        )
        for i in ids
    )
    return tuple(row for row in product(*lists)
                 if all(row[i-k] != row[j-k] for i, j in combinations(ids, 2)
                        if (i, j) in fixture.hits))


def projection(fixture: Fixture, ports: frozenset[int]) -> dict[Pair, Marks]:
    result: dict[Pair, Marks] = {}
    for r, a in product(range(3), range(4)):
        if (r == 0) != (a == Q) or any(fixture.old[i] == r for i in ports):
            continue
        opts = tuple(component_rows(fixture, k, a, ports) for k in range(0, N_POLES, 4))
        if all(opts):
            result[r, a] = tuple(c for group in opts for c in group[0])
    return result


def verdicts(fixture: Fixture, r: int, a: int, new: Marks, ports: frozenset[int],
             ) -> dict[str, bool]:
    old, full = (*fixture.old, r), (*new, 0, 1, 2)
    return {
        "reserve": all(
            (m == 0) == (c == Q) for m, c in zip(old, (*new, a), strict=True)
        ),
        "base-old": all(old[i] != old[j] for i, j in fixture.hits if j < N_POLES),
        "base-new": all(full[i] != full[j] for i, j in fixture.hits),
        "old-port": all(old[i] != r for i in ports),
        "new-port": all(full[i] != a for i in ports),
    }


def audit_cover(fixture: Fixture, r: int, a: int, new: Marks,
                ports: frozenset[int]) -> None:
    old, full = (*fixture.old, r), (*new, 0, 1, 2)
    require(all(verdicts(fixture, r, a, new, ports).values()), "joint endpoint audit")
    require(all(
        d <= BOUND
        for (i, j), d in fixture.squares.items()
        if full[i] == full[j] or (j < N_POLES and old[i] == old[j])
    ), "same-cell geometric bound")
    # All z-nonhits were bounded in support(); z-contact squares are <2.
    require(BOUND > Z_CONTACT_BOUND and len(fixture.hits)+len(ports) == FULL_EDGES,
            "full graph / contact gap")


def rows(t: int) -> tuple[Row, ...]:
    return tuple((old, new) for old in OLD
                 for new in permutations([a for a in range(4) if a != t], 2)
                 if (old[0] == 0) == (new[0] == Q) and (old[1] == 0) == (new[1] == Q))


def compatible(a: Row, b: Row, sign: int) -> bool:
    return separates(a[0], b[0], sign) and separates(a[1], b[1], sign)


def quotient(edges: tuple[Edge, ...], *, fixed: bool) -> tuple[bool, int]:
    """Branch on explicit rows after exhaustive bidirectional support pruning."""
    used = sorted({i for a, b, _ in edges for i in (a, b)})
    nodes = 0
    domains = {u: tuple(row for row in rows(u//6) if not fixed or row[0] == OLD[u % 6])
               for u in used}

    def visit(ds: dict[int, tuple[Row, ...]]) -> bool:
        nonlocal nodes
        nodes += 1
        changed = True
        while changed:
            changed = False
            for a, b, s in edges:
                for i, j in ((a, b), (b, a)):
                    keep = tuple(
                        r for r in ds[i] if any(compatible(r, v, s) for v in ds[j])
                    )
                    if not keep:
                        return False
                    changed |= keep != ds[i]
                    ds[i] = keep
        if all(len(ds[u]) == 1 for u in used):
            return all(compatible(ds[i][0], ds[j][0], s) for i, j, s in edges)
        x = min((u for u in used if len(ds[u]) > 1), key=lambda u: (len(ds[u]), u))
        return any(visit(ds | {x: (r,)}) for r in ds[x])

    return visit(domains), nodes


def main() -> None:
    mutation = argv[1] if len(argv) > 1 else ""
    require(mutation in ("", "drop-port", "old-collision", "new-collision"),
            "unknown control")
    fixture = build()
    ports = support(fixture, mutation)
    models = projection(fixture, ports)
    require(set(models) == {(0, Q), (2, 0), (2, 1), (2, 2)}, "profile")
    for (r, a), new in models.items():
        audit_cover(fixture, r, a, new, ports)
        print(f"72 sites, cutoff {BOUND}, ({r},{a}): {''.join(map(str, new))}")
    for fixed in (True, False):
        sat, nodes = quotient(CORE, fixed=fixed)
        require(not sat, "quotient unexpectedly SAT")
        print(f"quotient fixed-old={fixed}: UNSAT, {nodes} exhaustive search nodes")
    require(quotient(CORE[1:], fixed=False)[0], "quotient deletion control")
    print("quotient with first hit deleted: SAT")
    new = models[2, 0]
    old_fail = verdicts(fixture, 1, 0, new, ports)
    new_fail = verdicts(fixture, 2, new[min(PORTS)], new, ports)
    require({k for k, v in old_fail.items() if not v} == {"old-port"},
            "old control not isolated")
    require({k for k, v in new_fail.items() if not v} == {"new-port"},
            "new control not isolated")
    require(mutation != "old-collision", "old-port only")
    require(mutation != "new-collision", "new-port only")
    print("isolated controls: old-port, new-port")


if __name__ == "__main__":
    main()
