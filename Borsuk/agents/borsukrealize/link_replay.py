"""Exact replay of both legacy link-screen inputs and rejection controls."""

import json
import sys
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations
from pathlib import Path

type Edge = tuple[int, int]
type Adj = tuple[int, ...]


def require(ok: bool, label: str) -> None:
    if not ok:
        raise ValueError(label)


def bits(mask: int) -> tuple[int, ...]:
    out: list[int] = []
    while mask:
        low = mask & -mask
        out.append(low.bit_length() - 1)
        mask ^= low
    return tuple(out)


def clique(start: int, end: int) -> set[Edge]:
    return set(combinations(range(start, end), 2))


def cycle(start: int, n: int, step: int = 1) -> set[Edge]:
    return {
        (min(start + i, j), max(start + i, j))
        for i in range(n)
        if (j := start + (i + step) % n) != start + i
    }


def join(j: int, m: int, e: set[Edge]) -> set[Edge]:
    return clique(0, j) | {(i, k) for i in range(j) for k in range(j, j + m)} | e


def fixtures() -> list[tuple[str, int, set[Edge], str | None]]:
    f0 = (
        clique(0, 3)
        | cycle(3, 5)
        | cycle(8, 11)
        | cycle(8, 11, 4)
        | {(0, 3), (0, 5), (0, 13), (1, 4), (1, 7), (1, 8), (2, 6), (2, 12), (2, 18)}
    )
    f1 = f0 | {(0, 10)}
    return [
        ("base", 19, clique(0, 19) - f0, None),
        ("added_complement_edge", 19, clique(0, 19) - f1, None),
        ("reject_A", 10, join(8, 2, set()), "A"),
        ("reject_B", 11, join(7, 4, {(7, 8), (9, 10)}), "B"),
        ("reject_C", 11, join(6, 5, {(i, j) for i in (6, 7) for j in (8, 9, 10)}), "C"),
        (
            "reject_D_density",
            13,
            join(5, 8, {(i, j) for i in range(5, 8) for j in range(8, 13)}),
            "D:dense",
        ),
        (
            "reject_D_odd",
            11,
            join(5, 6, clique(5, 8) | clique(8, 11)),
            "D:two_disjoint_odd_cycles",
        ),
    ]


def adjacency(n: int, edges: set[Edge]) -> Adj:
    a = [0] * n
    for i, j in edges:
        a[i] |= 1 << j
        a[j] |= 1 << i
    return tuple(a)


def num_edges(a: Adj, w: int) -> int:
    return sum((a[i] & w).bit_count() for i in bits(w)) // 2


def induced_subsets(w: int) -> tuple[int, ...]:
    out: list[int] = []
    s = w
    while s:
        out.append(s)
        s = (s - 1) & w
    return tuple(out)


def components(a: Adj, w: int) -> tuple[int, ...]:
    out: list[int] = []
    while w:
        todo = w & -w
        seen = todo
        while todo:
            i = (todo & -todo).bit_length() - 1
            todo ^= 1 << i
            new = a[i] & w & ~seen
            seen |= new
            todo |= new
        out.append(seen)
        w &= ~seen
    return tuple(out)


def colourable(a: Adj, w: int, k: int) -> bool:
    if not w:
        return True
    if not k:
        return False
    v = w & -w
    rest = w ^ v
    for s in (*induced_subsets(rest & ~a[v.bit_length() - 1]), 0):
        if not num_edges(a, s) and colourable(a, rest ^ s, k - 1):
            return True
    return False


def violations(a: Adj) -> tuple[dict[int, int], set[str]]:
    """Check all A-D links and all maximal alpha<=2 subsets for E, with no caps."""
    n = len(a)
    full = (1 << n) - 1
    f = tuple(full ^ a[i] ^ (1 << i) for i in range(n))
    bad: set[str] = set()
    counts: Counter[int] = Counter()
    require(n <= 19, "bounded independent replay only")

    @cache
    def matching(s: int) -> int:
        if not s:
            return 0
        i = (s & -s).bit_length() - 1
        t = s ^ (1 << i)
        with_i = (1 + matching(t ^ (1 << j)) for j in bits(t & f[i]))
        return max(matching(t), max(with_i, default=0))

    def triangle(s: int) -> tuple[int, int, int] | None:
        return next(
            (
                (i, j, k)
                for i, j, k in combinations(bits(s), 3)
                if f[i] & (1 << j) and f[i] & (1 << k) and f[j] & (1 << k)
            ),
            None,
        )

    @cache
    def largest_alpha2_chi(s: int) -> int:
        t = triangle(s)
        if t is None:
            return s.bit_count() - matching(s)
        return max(largest_alpha2_chi(s ^ (1 << i)) for i in t)

    def visit(j: int, w: int, rest: int) -> None:
        counts[j] += 1
        if j == 8 and w.bit_count() >= 2:
            bad.add("A")
        if j == 7 and num_edges(a, w) >= 2:
            bad.add("B")
        if j == 6 and any(num_edges(a, c) > c.bit_count() for c in components(a, w)):
            bad.add("C")
        if j == 5:
            masks = induced_subsets(w)
            if any(num_edges(a, s) > 2 * s.bit_count() - 2 for s in masks):
                bad.add("D:dense")
            if not colourable(a, w, 4):
                bad.add("D:chi>=5")
            if any(
                s & (w & -w) and not colourable(a, s, 2) and not colourable(a, w ^ s, 2)
                for s in masks
            ):
                bad.add("D:two_disjoint_odd_cycles")
        if largest_alpha2_chi(w) > 9 - j:
            bad.add("E")
        if j < 8:
            for i in bits(rest):
                visit(j + 1, w & a[i], rest & a[i] & ~((2 << i) - 1))

    visit(0, full, full)
    return dict(sorted(counts.items())), bad


def peel_controls() -> None:
    full = clique(0, 19)
    base = full - fixtures()[0][2]
    plus = base | {(0, 10), (1, 10), (2, 10), (2, 9)}
    order = (
        (3, 7),
        (1, 8),
        (4, 5),
        (0, 13),
        (5, 6),
        (2, 18),
        (8, 15),
        (9, 16),
        (11, 11),
        (14, 14),
        (10, 17),
    )
    rows, cols = zip(*order, strict=True)
    diag = {(i, i) for i in range(19)}

    def minor(lo: set[Edge], hi: set[Edge]) -> bool:
        return all((min(r, c), max(r, c)) in lo for r, c in order) and all(
            (min(r, c), max(r, c)) not in hi
            for i, r in enumerate(rows)
            for c in cols[i + 1 :]
        )

    require(minor(base | diag, plus | diag), "both witness minors")
    require(not minor((base | diag) - {(3, 7)}, plus | diag), "lost pivot rejected")
    require(not minor(base | diag, plus | diag | {(3, 18)}), "upper leak rejected")
    print("stress minor: both pass; lost pivot and upper leak rejected")


def metric_controls() -> None:
    # Rectangle: scale the coordinates by 5 to keep squared distances integral.
    r = ((0, 0), (3, 0), (3, 4), (0, 4))
    d = [[(a - c) ** 2 + (b - e) ** 2 for c, e in r] for a, b in r]
    require(max(map(max, d)) == 25, "rectangle diameter")
    require(
        {(i, j) for i, j in combinations(range(4), 2) if d[i][j] == 25}
        == {(0, 2), (1, 3)},
        "rectangle extra units",
    )
    require(all(d[i][j] != 25 for i, j in ((0, 3), (1, 2))), "rectangle pivots")
    # Nine orthonormal coordinate labels, divided by sqrt(2), have affine rank 8.
    s = [[Fraction(i != j) for j in range(9)] for i in range(9)]
    g = [[(s[0][i] + s[0][j] - s[i][j]) / 2 for j in range(1, 9)] for i in range(1, 9)]
    # (I+J)/2 is positive definite; and the defect support is diagonal.
    require(
        all(
            g[i][j] == (1 + (i == j)) * Fraction(1, 2)
            for i in range(8)
            for j in range(8)
        ),
        "simplex affine rank 8",
    )
    pivots = sum(all(s[i][j] == 1 for j in range(i + 1, 9)) for i in range(9))
    require(pivots == 9 and pivots <= len(g) + 2, "simplex pivot bound survives")
    line = (Fraction(0), Fraction(1, 2), Fraction(1))
    m = [[1 - (x - y) ** 2 for y in line] for x in line]
    det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] ** 2) - m[0][1] ** 2 * m[2][2]
    require(m[0][2] == 0 and det == Fraction(-1, 8), "sharp line determinant")
    print("metric controls: rectangle and simplex survive; line determinant -1/8")


def main() -> None:
    rows = fixtures()
    if sys.argv[1:] == ["--emit"]:
        for name, n, e, _ in rows:
            print(
                json.dumps(
                    {"family": name, "nv": n, "edges": sorted(e)}, separators=(",", ":")
                )
            )
        return
    require(len(sys.argv) == 2, "usage: link_replay.py LEGACY_OUTPUT")
    legacy = Path(sys.argv[1]).read_text(encoding="utf-8").splitlines()
    for (name, n, e, expected), line in zip(rows, legacy, strict=True):
        counts, bad = violations(adjacency(n, e))
        data: dict[str, str | list[str] | None] = json.loads(line)
        raw = data["violation"]
        old = raw[0] if isinstance(raw, list) else None
        require(data["family"] == name and old == expected, f"{name}: legacy {old!r}")
        require(
            (expected in bad) if expected else not bad, f"{name}: independent {bad!r}"
        )
        print(
            f"{name}: old={old}; full={','.join(sorted(bad)) or 'none'}; cliques={counts}"
        )
    base = rows[0][2]
    _, bad = violations(adjacency(19, base | {(0, 1)}))
    require(
        "E" in bad, "independent E rejection: triangle removed, at most two per colour"
    )
    print(f"reject_E (full evaluator only): {','.join(sorted(bad))}")
    peel_controls()
    metric_controls()


if __name__ == "__main__":
    main()
