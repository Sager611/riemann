"""Exhaust all actual old rows and exterior batches on two mixed three-paths."""

from collections.abc import Iterator
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from sys import argv

from chain_check import (
    T2,
    Box,
    I,
    Pair,
    add,
    anchor,
    d2,
    far_edges,
    label,
    rational,
    require,
    scale,
    sites,
    support,
)
from eight_extra_check import close_move
from hull_choice_check import COLOURS, PAIRS, attachment, components

N = 28
PointSpec = tuple[int, int]
ROLES: tuple[PointSpec, ...] = ((9, 4), (8, 4), (11, 6), (14, 5), (13, 5), (16, 4))
GUARDS: tuple[PointSpec, ...] = ((8, 6), (13, 4))
EXPECTED_PATHS = {(0, 1), (1, 2), (3, 4), (4, 5)}
DETACHED_HUES = (6, 6, 4, 4, 4, 6)
DEN = 10**12
# The omitted barycentric coordinate is recovered by unit mass; last entry is height.
DETACHED = (
    (-129862635520, 193901405651, 209508615516, 209508613356, 209508485103, 209518638008, 206715775982, -472852281985),
    (399128137932, -127488417755, -127488429945, -127488413105, -114160061822, 425427251954, 331126216561, 241507257692),
    (-117928503583, 395893354778, 358676084883, 395903359085, 348358021330, -129736665784, -123218545297, 239125139899),
    (191551032243, -104804826871, 166377820739, 226331053579, 197962788248, 226321044631, 226231161211, 476756427093),
    (-125641418695, 345990070209, -121667696935, 384840661682, 384792146945, -127201664286, -124706555226, -244800248210),
    (382005242967, -115437515615, 383221857396, -131059293181, -131059293403, 383508296994, 350569972092, -236869452830),
)
LOCK_HUES = (6, 6, 4, 5, 5, 4)
LOCKED = (
    (-102202020671, 205522741781, -132296820710, 218056250042, 218003737029, 218073590098, 199535151719, 475203835994),
    (371408270775, -113269662529, 360745475516, -134879857065, -125707172539, 409700792082, 318233972081, -255911668552),
    (201443336428, -121664720357, -115593541022, 206620161947, 207527718129, 207517667499, 206633187880, -473062731508),
    (-62751347868, 397935383619, 310078900262, 204980756333, 481762796453, -141122700889, -141125823527, 266915606316),
)
PointRow = tuple[int, tuple[int, ...], set[Pair]]


def ray(p: Box, hue: int, t: Q) -> Box:
    """Move towards the indicated anchor, inside the retained hull."""
    return add(scale(p, I.p(1 - t)), scale(anchor(hue), I.p(t)))


def outside(p: Box, parent: int, old: list[Box]) -> bool:
    """Separate a gate by height or a layer by its oriented height/support cut."""
    if parent in (8, 13, 18, 23):
        return p[8].lo > max(z[8].hi for z in old) or p[8].hi < min(z[8].lo for z in old)
    sign = 1 if old[parent][8].lo > 0 else -1
    inds = support(old[parent])
    def cut(z: Box) -> I:
        return z[8] * I.p(sign) + (old[parent][8] * I.p(sign) + old[8][8] * I.p(-1)) * I.p(2) * (
            I.p(Q(3, 2)) - sum((z[j] for j in inds), I.p(0))
        )
    return all(cut(z).lo >= cut(old[parent]).hi or i == parent for i, z in enumerate(old)) and cut(p).hi < cut(old[parent]).lo


def placement(old: list[Box], rays: list[Box], added: list[Box], hues: tuple[int, ...]) -> PointRow:
    """Compute exact full flags' data, without assuming any near-unit new edge."""
    nold = len(old) + len(rays)
    all_points = old + rays + added
    initial = tuple(min(support(z)) if i < N else label(z) for i, z in enumerate(all_points))
    require(initial[nold:] == hues, "changed strict hues")
    require(all(sum(z[j].lo for j in range(8)) <= 1 <= sum(z[j].hi for j in range(8)) for z in all_points),
            "barycentric mass not enclosed")
    require(all(-Q(1, 2) < z[8].lo <= z[8].hi < Q(1, 2) for z in all_points), "not in the height band")
    edges = far_edges(old, set())
    for i in range(N, len(all_points)):
        for j in range(i):
            d = d2(all_points[i], all_points[j])
            require(0 < d.lo <= d.hi < 1, f"incompatible or duplicate {j},{i}")
            if d.lo > T2:
                edges.add((j, i))
            else:
                require(d.hi < T2, f"ambiguous cutoff {j},{i}")
    return nold, initial, edges


def disjoint_paths(graph: PointRow) -> PointRow:
    """Fail if either far path or their independence is lost."""
    nold, _, edges = graph
    require({(i-nold, j-nold) for i, j in edges if i >= nold} == EXPECTED_PATHS, "paths merged or lost an edge")
    return graph


def decimal_point(row: tuple[int, ...]) -> Box:
    """Complete barycentric mass at 0 and contract the rational seed towards the centroid."""
    centre = rational((Q(1, 8),) * 8 + (Q(0),))
    rho = Q(1, 10**8)
    return add(scale(rational(tuple(Q(v, DEN) for v in (DEN - sum(row[:-1]), *row))), I.p(1-rho)),
               scale(centre, I.p(rho)))


def certify_nonparents(nold: int, edges: set[Pair]) -> None:
    """Each addition has an actual far neighbour short to every prototype."""
    for i, witness in enumerate((1, 0, 1, 4, 3, 4)):
        require(tuple(sorted((nold+i, nold+witness))) in edges and all(
            (p, nold+witness) not in edges for p in range(N)
        ), "an alleged nonparent may transfer its witness edge")


def lock_fixture(*, mutate: bool) -> PointRow:
    """Two compatible paths whose mixed leaves have anchored, contested lists."""
    old = sites()
    short = ((13, 4), (23, 4), (13, 1), (23, 2))
    rays = [ray(old[p], h, Q(1, 10**9)) for p, h in short]
    rays.extend(ray(old[p], 7, Q(6, 10**8)) for p in ((23,) if mutate else (13, 23)))
    a, b, c, d = map(decimal_point, LOCKED)
    graph = disjoint_paths(placement(old, rays, [a, b, attachment(1), c, d, attachment(-1)], LOCK_HUES))
    nold, initial, edges = graph
    certify_nonparents(nold, edges)
    active = {v for i, j in edges if initial[i] == initial[j] for v in (i, j)}
    require(active == {8, 13, 18, 23, 28, 29, 30, 31, *range(nold, nold+6)}, "unexpected lock activity")
    adj = tuple({j if i == v else i for i, j in edges if v in (i, j)} for v in range(len(initial)))
    for i, (p, _) in enumerate(short, N):
        require(adj[i] <= adj[p], "a removed active ray misses same-cutoff transfer")
    pins = {0, 1, 2, 3, 5, 6}
    for i, expected, long_ray in ((nold+2, {8, 13, 28, 30}, 32), (nold+5, {18, 23, 29, 31}, 33)):
        require(adj[i] & active & set(range(nold)) == expected, "wrong active gate contacts on a locked leaf")
        require(adj[i] - active == pins | {long_ray} and initial[long_ray] == 7, "wrong actual locked list")
    return graph


def fixture(*, mutate: bool, detached: bool) -> PointRow:
    """Either near-parent paths or rational points with no possible parent."""
    old = sites()
    guard_sites = ((13, 4), (23, 6)) if detached else GUARDS
    rays = [ray(old[p], j, Q(1, 10**9)) for p, j in guard_sites[int(mutate):]]
    if not detached:
        added = [close_move(old[p], p, j, mutate=False) for p, j in ROLES]
        require(all(outside(z, p, old) for z, (p, _) in zip(added, ROLES, strict=True)), "addition inside hull")
        return disjoint_paths(placement(old, rays, added, tuple(j for _, j in ROLES)))
    nold, initial, edges = disjoint_paths(placement(old, rays, list(map(decimal_point, DETACHED)), DETACHED_HUES))
    old_contacts = {(i, j-nold) for i, j in edges if i < N <= nold <= j}
    require(old_contacts == {(13, 2), (23, 5)}, "wrong old contacts on the nonparent paths")
    certify_nonparents(nold, edges)
    return nold, initial, edges


def colour_rows(domains: dict[int, frozenset[int]], adj: tuple[frozenset[int], ...]) -> Iterator[dict[int, int]]:
    """Enumerate all proper list rows via smallest domain and forward checking."""
    if not domains:
        yield {}
        return
    u = min(domains, key=lambda v: (len(domains[v]), v))
    for c in sorted(domains[u]):
        tail = {v: (xs - {c} if v in adj[u] else xs) for v, xs in domains.items() if v != u}
        if all(tail.values()):
            for row in colour_rows(tail, adj):
                yield row | {u: c}


def projections(nold: int, initial: tuple[int, ...], edges: set[Pair], *, contested: bool) -> None:
    """Count exact pair/old-row states for each block, their intersection, and each difference."""
    active = {v for i, j in edges if initial[i] == initial[j] for v in (i, j)}
    f = set(range(len(initial))) - active
    x = set(range(nold, nold + 3))
    y = set(range(nold + 3, len(initial)))
    require(x | y <= active, "a mixed leaf is not really active")
    require(set(range(8)) <= f, "a pinned anchor became active")
    adj = tuple(frozenset(j if i == v else i for i, j in edges if v in (i, j)) for v in range(len(initial)))
    relevant = active - set(range(N, nold)) if contested else active
    print(f"{len(initial)} points, {len(edges)} far edges, variable old sites {tuple(sorted(relevant - x - y))}")
    active_order = tuple(sorted(relevant))

    def mask_for(old_row: dict[int, int], lists: dict[int, frozenset[int]]) -> int:
        domains = {v: lists[v] - {old_row[w] for w in adj[v] & old_row.keys()} for v in x | y}

        def passes(block: set[int]) -> bool:
            a, b, c = sorted(block)
            return any(domains[a] - {j} and domains[c] - {j} for j in domains[b])

        return int(passes(x)) + 2 * int(passes(y))

    @lru_cache(maxsize=4096)
    def count_rows(signature: tuple[frozenset[int], ...]) -> tuple[int, ...]:
        lists = dict(zip(active_order, signature, strict=True))
        counts = [0, 0, 0, 0]
        for old_row in colour_rows({v: ls for v, ls in lists.items() if v < nold}, adj):
            counts[mask_for(old_row, lists)] += 1
        return tuple(counts)

    if contested:
        lists = {v: frozenset(COLOURS) - {initial[w] for w in adj[v] & f} for v in active_order}
        for example, mask in (((4, 8, 5, 5), 2), ((5, 5, 4, 8), 1), ((5, 5, 6, 6), 3)):
            row = dict(zip((8, 13, 18, 23), example, strict=True))
            require(all(c in lists[v] for v, c in row.items()) and all(
                row[i] != row[j] for i, j in edges if i in row and j in row
            ), "claimed old row not legal")
            require(mask_for(row, lists) == mask, "fixed old row has the wrong local projections")

    joint_pairs = 0
    totals = [0, 0, 0, 0]
    for p in PAIRS:
        bits = components(f, edges, list(initial), p)
        counts = [0, 0, 0, 0]
        for moves in product((False, True), repeat=len(bits)):
            ext = list(initial)
            for move, cc in zip(moves, bits, strict=True):
                if move:
                    for v in cc:
                        ext[v] = p[1] if initial[v] == p[0] else p[0]
            require(all(ext[i] != ext[j] for i, j in edges if i in f and j in f), "illegal exterior bit row")
            signature = tuple(frozenset(COLOURS) - {ext[w] for w in adj[v] & f} for v in active_order)
            counts = [a + b for a, b in zip(counts, count_rows(signature), strict=True)]
        joint_pairs += bool(counts[3])
        require(not counts[0], "an old row fails both blocks")
        if not p:
            if contested:
                require(all(counts[i] > 0 for i in (1, 2, 3)), "not incomparable with a nonempty intersection")
            else:
                require(not any(counts[:3]), "simple fixture has an unexpected rejected old row")
            print(f"No swap: neither / left only / right only / both = {tuple(counts)}")
        totals = [a + b for a, b in zip(totals, counts, strict=True)]
    print(f"All 37 options: exclusive counts {tuple(totals)}, jointly feasible pairs/options {joint_pairs}/37")
    require(joint_pairs == len(PAIRS), "not every tested option admits a joint row")


def main() -> None:
    """Replay geometry and full pair/old-row projections; a removed guard must fail."""
    require(argv[1:] in ([], ["--mutate"], ["--detached"], ["--detached", "--mutate"], ["--locks"],
                        ["--locks", "--mutate"]), "unknown arguments")
    mutate = "--mutate" in argv
    locks = "--locks" in argv
    graph = lock_fixture(mutate=mutate) if locks else fixture(mutate=mutate, detached="--detached" in argv)
    projections(*graph, contested=locks)


if __name__ == "__main__":
    main()
