"""First batch test: the two opposite gates can borrow in one colour pair."""

from fractions import Fraction as Q
from itertools import combinations
from math import ceil
from pathlib import Path

from amplify import R, line_contact
from replay import lists, p, require, swap, witness


def main() -> None:
    """Replay one common pair and compute its threshold for all copies."""
    rows = Path(__file__).with_name("relocated.tsv").read_text(encoding="utf-8")
    points, labels, blockers, edges, _ = witness(rows, line_contact)
    active, _ = lists(set(range(len(points))), labels, edges)
    frozen = {v: c for v, c in enumerate(labels) if v not in active}
    touched: list[tuple[int, int, int]] = []
    for gate, target in ((12, 4), (13, 0)):
        v = blockers[gate, target]
        c = labels[gate]
        require(swap(frozen, edges, v, c) == {v}, "not an unpinned singleton")
        touched.append((v, target, c))
    require(all({a, b} == {0, 4} for _, a, b in touched), "different colour pairs")
    final = frozen | dict(zip(active, (0, 4, 8, 8, 4, 0, 6, 2), strict=True))
    require(all(final[i] != final[j] for i, j in edges), "invalid batch extension")
    changed = [v for v, _, _ in touched]
    exterior = set(frozen)
    relevant = [
        (i, j)
        for i, j in combinations(range(len(points)), 2)
        if final[i] == final[j]
        or (
            i in exterior
            and j in exterior
            and (i in changed or j in changed)
            and labels[i] in (0, 4)
            and labels[j] in (0, 4)
        )
    ]
    bound = max(p._d2(points[i], points[j])[1] for i, j in relevant) + 5 * R
    require(bound < 1, "no shared strict threshold")
    print(f"Swap groups {changed} in {{0,4}}.", end=" ")
    print(f"Squared bound {ceil(10**9 * bound)}/10^9")
    require(bound <= Q(960805083, 10**9), "advertised threshold failed")


if __name__ == "__main__":
    main()
