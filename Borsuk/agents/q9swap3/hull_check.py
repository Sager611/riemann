"""Pessimistic list test for the full hull and arbitrary frozen additions."""

from itertools import combinations
from pathlib import Path
from sys import argv

from chain_check import BASE, RESERVE, require, sites, support
from orbit_check import M, N_OLD, Pool, bits, pool, roles, solve


OLD = sites()
RAYS = sum(len(support(p)) for p in OLD[8:])
PER_IMAGE = 32
BORROWERS_PER_IMAGE = 4


def reduce() -> tuple[Pool, list[tuple[int, ...]]]:
    """Keep the installed sites and 16 possible active additions, not frozen rows."""
    master = pool()
    start = N_OLD + RAYS
    ids = [*range(N_OLD), *(start + k * PER_IMAGE + i for k in range(4) for i in range(BORROWERS_PER_IMAGE))]
    remap = {v: i for i, v in enumerate(ids)}

    def project(mask: int) -> int:
        return sum(1 << remap[j] for j in bits(mask) if j in remap)

    new = Pool([master.vertices[i] for i in ids], [project(master.compat[i]) for i in ids],
               [project(master.far[i]) for i in ids], [project(master.mono[i]) for i in ids])
    allowed: list[tuple[int, ...]] = []
    max_labels = [support(x) for x in OLD]
    for i, v in enumerate(new.vertices):
        if any(v.initial in max_labels[j] for j in bits(new.far[i] & M)):
            new.mono[i] |= 1 << i  # full hull supplies a strict activation ray
        allowed.append((v.initial,))
        if i in BASE:
            allowed.append((v.initial,))
        elif i < N_OLD:
            allowed.append((*sorted(max_labels[i]), RESERVE))
        else:
            require(new.mono[i] & (1 << i) != 0, "borrower not activated by hull")
            allowed.append((v.initial, RESERVE))
    return new, allowed


def adaptive(data: Pool, domains: list[tuple[int, ...]]) -> None:
    """Search compatible active selections if there is no common table."""
    for k in range(len(data.vertices) - N_OLD + 1):
        for new in combinations(range(N_OLD, len(data.vertices)), k):
            selected = M | sum(1 << i for i in new)
            if any(selected & ~data.compat[i] for i in new):
                continue
            edge_set = set()
            for i in bits(selected):
                a = bool(data.mono[i] & selected)
                for j in bits(data.far[i] & selected & ~((1 << (i + 1)) - 1)):
                    edge_set.add((2 * i + a, 2 * j + bool(data.mono[j] & selected)))
            if solve(data, edge_set, (), domains) is None:
                print("No pessimistic repair: borrower indices", new)
                return
    print("All compatible subsets have adaptive pessimistic repairs")


def main() -> None:
    """Verify exactly a guarded role table or find its smallest failing scaffold."""
    data, allowed = reduce()
    edges = roles(data)
    print(f"{len(data.vertices)} active-scaffold candidates; {len(edges)} attainable role edges")
    if argv[1:] == ["--discover"]:
        table = solve(data, edges, (), allowed)
        if table is not None:
            print("".join(str(c) for c in table))
        else:
            adaptive(data, allowed)
        return
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    table = [int(c) for c in Path(__file__).with_name("hull_table.txt").read_text(encoding="utf-8").strip()]
    require(len(table) == len(allowed), "wrong table length")
    if argv[1:]:
        i, j = next((i, j) for i, j in sorted(edges) if len(allowed[i]) > 1 and table[j] in allowed[i])
        table[i] = table[j]
    require(all(c in allowed[i] for i, c in enumerate(table)), "bad pessimistic palette")
    require(all(table[i] != table[j] for i, j in edges), "pessimistic role collision")
    print("All compatible selections pass even with arbitrary frozen additions")


if __name__ == "__main__":
    main()
