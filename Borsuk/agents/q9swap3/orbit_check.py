"""Exact four-image compatibility and common-pair table over all subfamilies."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from json import loads
from pathlib import Path
from sys import argv
from typing import TypeAlias

from chain_check import (
    BASE,
    DEN,
    T2,
    Box,
    I,
    Pair,
    add,
    anchor,
    fixture,
    label,
    require,
    scale,
    support,
)
from port_geometry import additions, nearest

CUBE = 10**12
D2_DEN = 2 * CUBE**2
N_OLD = 28
M = (1 << N_OLD) - 1
COLOURS = tuple(range(9))
PERMS = ((0, 1, 2, 3), (3, 2, 1, 0))
NEUTRAL = ((4, 5, 6, 7), (6, 7, 4, 5))
Grid: TypeAlias = tuple[Pair, ...]


@dataclass(frozen=True)
class Vertex:
    """A point with a strict label or a pinned least-index site label."""

    box: Grid
    initial: int
    parent: int


@dataclass(frozen=True)
class Pool:
    """All candidates fit the mandatory sites; masks distinguish clash and farness."""

    vertices: list[Vertex]
    compat: list[int]
    far: list[int]
    mono: list[int]


def grid(p: Box) -> Grid:
    """Enclose each coordinate on a common rational grid."""
    return tuple(((v.lo * CUBE).__floor__(), (v.hi * CUBE).__ceil__()) for v in p)


def d2(a: Grid, b: Grid) -> Pair:
    """Integer enclosure for 2 CUBE² times distance squared."""
    lo = hi = 0
    for i, ((p, q), (r, s)) in enumerate(zip(a, b, strict=True)):
        x, y = p - s, q - r
        weight = 2 if i == 8 else 1
        lo += weight * (0 if x <= 0 <= y else min(x * x, y * y))
        hi += weight * max(x * x, y * y)
    return lo, hi


def bits(mask: int) -> tuple[int, ...]:
    """Increasing indices of set bits."""
    out: list[int] = []
    while mask:
        bit = mask & -mask
        out.append(bit.bit_length() - 1)
        mask ^= bit
    return tuple(out)


def pool(*, ports: bool = False) -> Pool:
    """Build the four images, contracted equally, plus optional short old guards."""
    pts, old_labels, unit, _ = fixture(mutate=False)
    out = [Vertex(grid(pts[i]), old_labels[i], i) for i in range(N_OLD)]
    for i in range(8, N_OLD):
        for j in sorted(support(pts[i])):
            ray = add(scale(pts[i], I.p(1 - Q(1, DEN))), scale(anchor(j), I.p(Q(1, DEN))))
            require(label(ray) == j, "strict ray label")
            out.append(Vertex(grid(ray), j, i))
    origin = (*(I.p(Q(1, 8)) for _ in BASE), I.p(0))
    fresh = pts[N_OLD:] + (additions(pts) if ports else [])
    for low, neutral in product(PERMS, NEUTRAL):
        perm = (*low, *neutral, 8)
        for pt in fresh:
            p = tuple(pt[k] for k in perm)
            y = add(scale(p, I.p(1 - Q(1, DEN))), scale(origin, I.p(Q(1, DEN))))
            out.append(Vertex(grid(y), nearest(y), -1))
    compat = [1 << i for i in range(len(out))]
    far = [0] * len(out)
    mono = [0] * len(out)
    for (i, a), (j, b) in combinations(enumerate(out), 2):
        low, high = d2(a.box, b.box)
        require(low > 0, f"indistinct candidates: {i}, {j}")
        old = a.parent >= 0 and b.parent >= 0
        edge = (min(a.parent, b.parent), max(a.parent, b.parent)) in unit if old else low > T2 * D2_DEN
        if not old:
            if low > D2_DEN:
                require(i >= N_OLD and j >= N_OLD, "candidate fails a retained site")
                continue
            require(high <= D2_DEN, f"unit compatibility ambiguous: {i}, {j}")
            require(edge or high <= T2 * D2_DEN, f"strict cutoff ambiguous: {i}, {j}")
        else:
            require((low > T2 * D2_DEN) == edge and (edge or high <= T2 * D2_DEN), "old lift mismatch")
        compat[i] |= 1 << j
        compat[j] |= 1 << i
        if edge:
            far[i] |= 1 << j
            far[j] |= 1 << i
            if a.initial == b.initial:
                mono[i] |= 1 << j
                mono[j] |= 1 << i
    require(all(mask & M == M for mask in compat), "pool does not retain all sites")
    return Pool(out, compat, far, mono)


def state(pool_data: Pool, i: int, j: int, *, a: bool, b: bool, forced: int = M, banned: int = 0) -> bool:
    """Existence of the two endpoint flags, witnessed by at most two extra vertices."""
    selected = forced | 1 << i | 1 << j
    if selected & banned or any(selected & ~pool_data.compat[k] for k in bits(selected)):
        return False
    mi, mj = pool_data.mono[i], pool_data.mono[j]
    if (not a and mi & selected) or (not b and mj & selected):
        return False
    allowed = ~banned & ~((-1 if not a else 0) & mi) & ~((-1 if not b else 0) & mj)
    for k in bits(selected):
        allowed &= pool_data.compat[k]
    need_i, need_j = a and mi & selected == 0, b and mj & selected == 0
    wi, wj = mi & allowed, mj & allowed
    if (need_i and not wi) or (need_j and not wj):
        return False
    return not (need_i and need_j) or any(pool_data.compat[k] & wj for k in bits(wi))


def roles(pool_data: Pool, forced: int = M, banned: int = 0) -> set[Pair]:
    """Pairs of colour variables that can meet at the cutoff in one admissible input."""
    out: set[Pair] = set()
    for i, a in enumerate(pool_data.vertices):
        for j in bits(pool_data.far[i] & ~((1 << (i + 1)) - 1)):
            b = pool_data.vertices[j]
            for ia, ja in product((False, True), repeat=2):
                if state(pool_data, i, j, a=ia, b=ja, forced=forced, banned=banned):
                    x = 2 * (a.parent if ia and a.parent >= 0 else i) + ia
                    y = 2 * (b.parent if ja and b.parent >= 0 else j) + ja
                    out.add((min(x, y), max(x, y)))
    return out


def domain(pool_data: Pool, k: int, pair: tuple[int, ...]) -> tuple[int, ...]:
    """Unrestricted active colours; exterior either keeps or exchanges the pair."""
    v, active = divmod(k, 2)
    initial = pool_data.vertices[v].initial
    if v < 8:
        return (initial,)
    if active:
        return COLOURS
    return pair if initial in pair else (initial,)


def solve(pool_data: Pool, adj: set[Pair], pair: tuple[int, ...], allowed: list[tuple[int, ...]] | None = None) -> list[int] | None:
    """Find a role table by finite search; checking it needs no external dependency."""
    from pysat.solvers import Solver

    n = 2 * len(pool_data.vertices)
    if allowed is None:
        allowed = [domain(pool_data, i, pair) for i in range(n)]
    require(len(allowed) == n, "wrong role domain count")

    def var(i: int, c: int) -> int:
        return 9 * i + c + 1

    with Solver(name="glucose3") as sol:
        for i, cols in enumerate(allowed):
            sol.add_clause([var(i, c) for c in cols])
            for a, b in combinations(cols, 2):
                sol.add_clause([-var(i, a), -var(i, b)])
        for i, j in sorted(adj):
            for c in sorted(set(allowed[i]) & set(allowed[j])):
                sol.add_clause([-var(i, c), -var(j, c)])
        if not sol.solve():
            return None
        model = sol.get_model()
        require(model is not None, "missing positive assignment")
        selected = set(model or ())
        return [next(c for c in cols if var(i, c) in selected) for i, cols in enumerate(allowed)]


def valid(pool_data: Pool, adj: set[Pair], pair: tuple[int, ...], colours: list[int]) -> None:
    """Check only logical and geometric conditions; no trust in the search engine."""
    require(pair == () or len(pair) == 2 and 0 <= pair[0] < pair[1] <= 8, "bad pair")
    require(len(colours) == 2 * len(pool_data.vertices), "bad table size")
    require(all(c in domain(pool_data, i, pair) for i, c in enumerate(colours)), "bad table domain")
    require(all(colours[i] != colours[j] for i, j in adj), "repeated colour on an attainable edge")


def main() -> None:
    """Classify geometry before searching or verifying."""
    args = [x for x in argv[1:] if x != "--ports"]
    ports = "--ports" in argv[1:]
    data = pool(ports=ports)
    adj = roles(data)
    print(f"{len(data.vertices)} points; {sum(m.bit_count() - 1 for m in data.compat) // 2} compatible pairs; {len(adj)} attainable role edges")
    if args == ["--discover"]:
        for p in ((), *combinations(COLOURS, 2)):
            table = solve(data, adj, p)
            if table is not None:
                valid(data, adj, p, table)
                print(p, "".join(str(i) for i in table))
                return
        print("No universal role table; not an adaptive obstruction")
        return
    require(args in ([], ["--mutate"]), "unknown arguments")
    file = "port_table.json" if ports else "orbit_table.json"
    pair, text = loads(Path(__file__).with_name(file).read_text(encoding="utf-8"))
    colours = [int(c) for c in text]
    if args:
        i, j = next((i, j) for i, j in sorted(adj) if len(domain(data, i, tuple(pair))) > 1 and colours[j] in domain(data, i, tuple(pair)))
        colours[i] = colours[j]
    valid(data, adj, tuple(pair), colours)
    print("All compatible subfamilies pass with " + (f"pair {pair}" if pair else "no exterior changes"))


if __name__ == "__main__":
    main()
