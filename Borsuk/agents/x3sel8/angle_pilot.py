"""Exact integer-bearing pilots for a relaxed eight-vertex selector."""

from itertools import combinations, permutations, product
from random import Random

Shape = tuple[int, int, int]
Group = tuple[int, ...]
Groups = tuple[Group, Group, Group]
Edge = tuple[int, int]
TURN = 360
SLOT = 120


def fans(bearings: Group, owner: int) -> tuple[Group, ...]:
    """All legal half-open label tuples, including coincident bearings."""
    if not bearings:
        return ((),)
    return tuple(sorted({
        tuple(p[((a - s) % TURN) // SLOT] for a in bearings)
        for s in bearings
        for p in permutations((owner, 3, 4))
    }))


def edge_bit(edge: Edge) -> int:
    return 1 << (8 * edge[0] + edge[1])


def problem(groups: Groups, *, floor: int = 60) -> tuple[int, tuple[int, ...], tuple[int, ...]]:
    angles = sum(groups, ())
    owners = tuple(i for i, g in enumerate(groups) for _ in g)
    edges = tuple(
        (i, j) for i, j in combinations(range(len(angles)), 2)
        if owners[i] != owners[j] and floor < (angles[i] - angles[j]) % TURN < TURN - floor
    )
    allowed = sum(map(edge_bit, edges))
    rows = tuple(sorted({
        sum(edge_bit((i, j)) for i, j in edges if row[i] == row[j])
        for fs in product(*(fans(g, i) for i, g in enumerate(groups)))
        if (row := sum(fs, ())) or not angles
    }))
    triangles = tuple(
        mask for i, j, k in combinations(range(len(angles)), 3)
        if (mask := edge_bit((i, j)) | edge_bit((i, k)) | edge_bit((j, k))) & allowed == mask
    )
    return allowed, rows, triangles


def blocker(full: int, rows: tuple[int, ...], triangles: tuple[int, ...]) -> int | None:
    visited: set[int] = set()

    def descend(mask: int) -> int | None:
        if mask in visited:
            return None
        visited.add(mask)
        if any(not (mask & row) for row in rows):
            return None
        c = next((t for t in triangles if mask & t == t), 0)
        if c == 0:
            return mask
        while c:
            low = c & -c
            c ^= low
            result = descend(mask ^ low)
            if result is not None:
                return result
        return None

    return descend(full)


def edge_list(mask: int) -> tuple[Edge, ...]:
    return tuple((i, j) for i, j in combinations(range(8), 2) if edge_bit((i, j)) & mask)


def sample(rng: Random, count: int, draw: int) -> Group:
    if draw % 2 or not count:
        return tuple(sorted(rng.randrange(TURN) for _ in range(count)))
    phase = rng.randrange(TURN)
    return tuple(sorted((phase + (i * TURN // count) + rng.randint(-20, 20)) % TURN for i in range(count)))


def run(shape: Shape, floor: int) -> None:
    rng = Random(823)
    for draw in range(2000):
        a, b, c = (sample(rng, q, draw) for q in shape)
        groups = (a, b, c)
        allowed, rows, triangles = problem(groups, floor=floor)
        out = blocker(allowed, rows, triangles)
        if out is None:
            continue
        for edge in edge_list(out):
            bit = edge_bit(edge)
            if all((out ^ bit) & row for row in rows):
                out ^= bit
        print(shape, floor, draw + 1, groups, edge_list(out), flush=True)
        return
    print(shape, floor, "no blocked sampled angle cell", flush=True)


if __name__ == "__main__":
    for f in (60, 75, 83):
        for counts in ((0, 4, 4), (2, 2, 4)):
            run(counts, f)
