"""Find a disjoint double-loan packet on the same retained hull."""

from fractions import Fraction as Q
from itertools import combinations, permutations, product

from chain_check import Box, d2, fixture, label, require, sites
from neutral_trap_geometry import traps
from path_check import ray
from port_check import contraction

Alignment = tuple[tuple[int, ...], int]


def move(p: Box, a: Alignment) -> Box:
    perm, sign = a
    return (*(p[i] for i in perm), p[8] if sign == 1 else -p[8])


def packet() -> tuple[list[Box], Box]:
    points, _, _, blockers = fixture(mutate=False)
    core = [points[28], points[30], traps(points)[0]]
    private = [points[blockers[i, j]] for i in (0, 2) for j in range(1, 8)]
    return [contraction(p) for p in core+private], ray(points[9], 4, Q(1, 10**9))


def main() -> None:
    p = sites()
    block, guard = packet()
    chain, _, _, _ = fixture(mutate=False)
    off_hue = [contraction(chain[j]) for j in (29, 31)]
    n, fit, independent = 0, 0, 0
    for low, high, sign in product(permutations(range(4)), permutations(range(4, 8)), (-1, 1)):
        a = (low+high, sign)
        if {move(z, a) for z in p[8:]} != set(p[8:]):
            continue
        n += 1
        if low[0] != 0:
            continue
        targets = tuple(p.index(move(p[j], a)) for j in (9, 20))
        if set(targets) & {9, 20}:
            continue
        other = [move(z, a) for z in block]
        mate = move(guard, a)
        cross = [d2(z, y) for z, y in product([guard, *block], [mate, *other])]
        if any(d.lo > 1 for d in cross):
            continue
        require(all(0 < d.lo <= d.hi < 1 for d in cross), "unresolved cross geometry")
        fit += 1
        if any(d.hi >= Q(9999999, 10**7) for d in cross):
            continue
        independent += 1
        print(a, "ports", targets, "hues", tuple(map(label, other[:3])))
        extra = off_hue + [move(z, a) for z in off_hue]
        core = [*p, guard, mate, *block, *other]
        compatible = [i for i, x in enumerate(extra) if all(d2(x, y).hi < 1 for y in core)]
        excluded = [i for i, x in enumerate(extra) if any(d2(x, y).lo > 1 for y in core)]
        require(set(compatible) | set(excluded) == set(range(4)), "undecided extra compatibility")
        pairs = [(i, j) for i, j in combinations(compatible, 2) if d2(extra[i], extra[j]).hi < 1]
        print("  compatible extra indices", compatible, "pairs", pairs)
    require(n == 64, "unexpected hull isometry count")
    print(f"{fit} disjoint-layer fusions are compatible; {independent} have no cross far edge")


if __name__ == "__main__":
    main()
