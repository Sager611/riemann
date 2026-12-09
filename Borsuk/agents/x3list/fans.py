"""Exhaust exact per-owner 120° fans at the equilateral endpoint."""

from functools import cmp_to_key
from itertools import combinations, permutations, product


type Point = tuple[int, int, int, int]
type Direction = tuple[int, int]
type Edge = tuple[int, int]
type Pattern = tuple[int, ...]

SCALE = 10**8
SQUARE = SCALE**2
COLORS = (0, 1, 2)


def require(condition: bool, reason: str) -> None:
    if not condition:
        raise ValueError(reason)


def turn(a: int, b: int) -> Direction:
    return -b, a - b


def orbit(p: Point) -> tuple[Point, Point, Point]:
    a, b, c, d = p
    return p, (*turn(a, b), *turn(c, d)), (b - a, -a, d - c, -c)


def sq(a: int, b: int) -> int:
    return a * a - a * b + b * b


def d2(p: Point, q: Point) -> int:
    a, b, c, d = (v - w for v, w in zip(p, q, strict=True))
    return sq(a, b) + sq(c, d)


def far(p: Point, q: Point) -> bool:
    return 10**6 * d2(p, q) >= 998001 * 3 * SQUARE


def phase(a: int, b: int) -> tuple[int, Direction]:
    for i in COLORS:
        if a > 0 and b >= 0:
            return i, (a, b)
        a, b = b - a, -a
    raise ValueError("zero direction")


def det(a: Direction, b: Direction) -> int:
    return a[0] * b[1] - a[1] * b[0]


def graph(points: tuple[Point, ...]) -> set[Edge]:
    return {(i, j) for i, j in combinations(range(len(points)), 2)
            if far(points[i], points[j])}


def geometry(patch: tuple[Point, ...], extra: tuple[Point, ...] = ()) -> tuple[Pattern, tuple[frozenset[int], ...]]:
    contacts = orbit((SCALE, 0, 0, 0))
    exterior = contacts + extra
    full = exterior + patch
    require(len(set(full)) == len(full), "distinct points")
    require(all(d2(p, (0, 0, 0, 0)) <= SQUARE for p in full), "ball")
    require(all(d2(p, q) <= 3 * SQUARE for p, q in combinations(full, 2)), "diameter")
    require(all(16 * sq(*p[2:]) > 3 * SQUARE for p in patch), "patch depth")
    require(all(16 * sq(*p[2:]) <= 3 * SQUARE for p in exterior), "exterior depth")

    def owner(p: Point) -> int:
        ds = [d2(p, c) for c in contacts]
        require(ds.count(min(ds)) == 1, "unique owners")
        return ds.index(min(ds))

    frozen = tuple(map(owner, exterior))
    require(all(frozen[i] != frozen[j] for i, j in graph(exterior)), "frozen exterior")
    lists = tuple(frozenset(range(5)).difference(c for z, c in zip(exterior, frozen, strict=True) if far(x, z))
                  for x in patch)
    owners = tuple(map(owner, patch))
    require(all(c in allowed for c, allowed in zip(owners, lists, strict=True)), "owner in actual list")
    return owners, lists


def options(k: int, points: tuple[Point, ...], owners: Pattern, edges: set[Edge]) -> set[Pattern]:
    n = len(points)
    indices = [i for i in range(n) if owners[i] == k]
    if not indices:
        return {(-1,) * n}
    readings = {i: phase(*points[i][2:]) for i in indices}
    events = sorted(indices, key=cmp_to_key(lambda i, j: -det(readings[i][1], readings[j][1])))
    local = {(i, j) for i, j in edges if owners[i] == owners[j] == k}
    sectors = {i: readings[i][0] for i in indices}
    result: set[Pattern] = set()

    def record() -> None:
        if any(sectors[i] == sectors[j] for i, j in local):
            return
        for perm in permutations((k, 3, 4)):
            result.add(tuple(perm[sectors[i]] if i in sectors else -1 for i in range(n)))

    record()
    leader = events[0]
    for i in events:
        if det(readings[leader][1], readings[i][1]):
            record()
            leader = i
        sectors[i] = (sectors[i] - 1) % 3
    # All events crossed: a cyclic shift of the first labelling. No extra pattern.
    return result


def compatible(a: Pattern, b: Pattern, edges: set[Edge]) -> bool:
    return not any((a[i] >= 0 and a[i] == b[j]) or (a[j] >= 0 and a[j] == b[i])
                   for i, j in edges)


def amalgamate(patch: tuple[Point, ...], owners: Pattern, edges: set[Edge]) -> tuple[Pattern | None, tuple[int, ...]]:
    choices = tuple(tuple(sorted(options(k, patch, owners, edges))) for k in COLORS)
    counts = tuple(map(len, choices))
    e01, e02, e12 = ({(i, j) for i, j in edges if {owners[i], owners[j]} == {k, m}}
                     for k, m in combinations(COLORS, 2))
    for a in choices[0]:
        neighbours = [c for c in choices[2] if compatible(a, c, e02)]
        for b in choices[1]:
            if not compatible(a, b, e01):
                continue
            for c in neighbours:
                if compatible(b, c, e12):
                    return tuple(map(max, zip(a, b, c, strict=True))), counts
    return None, counts


WIRE = (
    (100, 0, 86732519, -22568011), (-100, -100, 86732612, -22567872),
    (71527502, -14226399, -17326818, 49942510), (-42984533, 14011234, -90126842, -80525846),
    (42984533, 56995767, 28922908, 96451199), (-71527502, -85753901, -69347099, -27389829),
)
SELECTIVE = ((1000, 0, 99950000, 0), (77289289, -8223388, -33485976, 32978048),
             (-26509265, 44685484, -69362708, -84656354))
PENTAGON = ((91041080, 0), (78123240, 99980000), (-42758280, 61791040),
            (-104549320, -61791040), (-21856760, -99980000))


def main() -> None:
    require(compatible((3, -1), (-1, 4), {(0, 1)}), "missing entries do not conflict")
    require(not compatible((-1, 3), (3, -1), {(0, 1)}), "shared conflict in reverse orientation")
    require(phase(1, 0) == (0, (1, 0)) and phase(0, 1) == (1, (1, 0))
            and phase(-1, -1) == (2, (1, 0)), "120 degree ties")
    pentagon = tuple((34641016, 0, c, d) for c, d in PENTAGON)
    ext_w = orbit((87728373, 0, 0, 0))[1:]
    ext = tuple((a, b, -19 * c // 40, -19 * d // 40) for (a, b, _, _), (c, d) in product(ext_w, PENTAGON))
    for name, patch, extra in (
        ("selective", tuple(q for p in SELECTIVE for q in orbit(p)), ()),
        ("wire", tuple(q for p in WIRE for q in orbit(p)), ()),
        ("pentagon", pentagon, ext),
    ):
        owners, lists = geometry(patch, extra)
        edges = graph(patch)
        coloring, counts = amalgamate(patch, owners, edges)
        if coloring is not None:
            require(all(coloring[i] != coloring[j] for i, j in edges), "proper output")
            require(all(c in ls for c, ls in zip(coloring, lists, strict=True)), "actual lists")
        print(name, counts, coloring)


if __name__ == "__main__":
    main()
