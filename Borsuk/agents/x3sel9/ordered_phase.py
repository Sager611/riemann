"""Replay ordered 2-SAT and deletion certificates on exact bearing graphs."""

# ruff: noqa: INP001
from collections import deque
from dataclasses import dataclass
from itertools import pairwise, permutations, product
from sys import argv, stdout

Edge = tuple[int, int]
Arc = tuple[int, Edge | None]
Order = tuple[tuple[int, ...], ...]


@dataclass(frozen=True)
class Case:
    """120 degrees in ticks; rows are (owner, bearing); edges are cross-owner."""

    width: int
    rows: tuple[tuple[int, int], ...]
    edges: tuple[Edge, ...]

    def induced(self, keep: frozenset[int]) -> "Case":
        """Keep exactly these named patch vertices, renumbering edges."""
        ids = {v: i for i, v in enumerate(sorted(keep))}
        return Case(
            self.width,
            tuple(self.rows[v] for v in ids),
            tuple((ids[v], ids[w]) for v, w in self.edges if v in ids and w in ids),
        )


def _require(message: str, *, ok: bool) -> None:
    if not ok:
        raise ValueError(message)


def _parse(case: Case) -> tuple[tuple[int, ...], ...]:
    return tuple(
        tuple(sorted({a % case.width for i, a in case.rows if i == owner}))
        for owner in range(3)
    )


def _colours(case: Case, order: Order, starts: tuple[int, ...]) -> tuple[int, ...]:
    # Starts use twice the bearing tick resolution: odd values are midpoints.
    width = 2 * case.width
    return tuple(
        order[i][((2 * a - starts[i]) % (3 * width)) // width] for i, a in case.rows
    )


def _safe(case: Case, order: Order, starts: tuple[int, ...]) -> bool:
    colour = _colours(case, order, starts)
    return all(colour[v] != colour[w] for v, w in case.edges)


def _finish(arcs: list[list[Arc]]) -> list[int]:
    seen = [False] * len(arcs)
    finished: list[int] = []
    for v in range(len(arcs)):
        if seen[v]:
            continue
        seen[v] = True
        frames = [(v, iter(arcs[v]))]
        while frames:
            w, outgoing = frames[-1]
            arc = next(outgoing, None)
            if arc is None:
                finished.append(w)
                frames.pop()
            elif not seen[arc[0]]:
                seen[arc[0]] = True
                frames.append((arc[0], iter(arcs[arc[0]])))
    return finished


def _components(arcs: list[list[Arc]]) -> list[int]:
    reverse: list[list[int]] = [[] for _ in arcs]
    for v, row in enumerate(arcs):
        for w, _ in row:
            reverse[w].append(v)
    ids = [-1] * len(arcs)
    for group, v in enumerate(reversed(_finish(arcs))):
        if ids[v] != -1:
            continue
        ids[v] = group
        pending = [v]
        while pending:
            for w in reverse[pending.pop()]:
                if ids[w] == -1:
                    ids[w] = group
                    pending.append(w)
    return ids


def _support(arcs: list[list[Arc]], start: int, stop: int) -> set[int]:
    prev: dict[int, Arc] = {start: (start, None)}
    queue = deque([start])
    while stop not in prev:
        v = queue.popleft()
        for w, tag in arcs[v]:
            if w not in prev:
                prev[w] = (v, tag)
                queue.append(w)
    used: set[int] = set()
    while stop != start:
        stop, tag = prev[stop]
        if tag is not None:
            used.update(tag)
    return used


def solve(case: Case, order: Order) -> tuple[tuple[int, ...] | None, frozenset[int]]:
    """Return verified starts or endpoint support of a contradiction."""
    rows = _parse(case)
    thresholds = ((i, t) for i, row in enumerate(rows) for t in row)
    variables = {tag: 2 * k for k, tag in enumerate(thresholds)}
    arcs: list[list[Arc]] = [[] for _ in range(2 * len(variables))]
    for i, row in enumerate(rows):
        for t, u in pairwise(row):
            p, q = variables[i, t], variables[i, u]
            arcs[p].append((q, None))
            arcs[q ^ 1].append((p ^ 1, None))
    for edge in case.edges:
        (i, a), (j, b) = (case.rows[v] for v in edge)
        k, t = divmod(a, case.width)
        ell, u = divmod(b, case.width)
        p, q = variables[i, t], variables[j, u]
        for e, f in product(range(2), repeat=2):
            c = order[i][(k - e) % 3]
            if c != order[j][(ell - f) % 3]:
                continue
            arcs[p + e].append(((q + f) ^ 1, edge))
            arcs[q + f].append(((p + e) ^ 1, edge))
    ids = _components(arcs)
    for p in variables.values():
        if ids[p] == ids[p ^ 1]:
            return None, frozenset(_support(arcs, p, p ^ 1) | _support(arcs, p ^ 1, p))
    phases = tuple(
        next(
            (2 * t for t in row if ids[variables[i, t]] > ids[variables[i, t] ^ 1]),
            case.width + row[-1],
        )
        if row
        else 0
        for i, row in enumerate(rows)
    )
    _require("invalid decoded phases", ok=_safe(case, order, phases))
    return phases, frozenset()


def _ladder(m: int) -> Case:
    rows = []
    edges = []
    width = 240000 * (m + 1)
    for j in range(1, m + 1):
        i = (j + 1) % 2
        rows.extend(((i, j), (1 - i, width + j - 1)))
        edges.append((2 * j - 2, 2 * j - 1))
    rows.extend(((0, 2 * width + 1), (1, 2 * width + m - 1)))
    edges.extend(((2 * m - 2, 2 * m + 1), (1, 2 * m)))
    edges.extend((2 * j - 2, 2 * m) for j in range(2, m, 2))
    return Case(width, tuple(rows), tuple(edges))


def _grid(q: int) -> Case:
    width = 8 * q
    circle = width * 3
    rows = tuple(product(range(2), range(circle)))
    edges = tuple(
        (a, circle + b)
        for a, b in product(range(circle), repeat=2)
        if min((a - b) % circle, (b - a) % circle) >= width - 4
    )
    return Case(width, rows, edges)


def _orders() -> tuple[Order, ...]:
    both = product(permutations((0, 3, 4)), permutations((1, 3, 4)))
    return tuple((*pair, (2, 3, 4)) for pair in both)


def _direct(case: Case, order: Order) -> bool:
    events = tuple((*[2 * t for t in row], 2 * case.width - 1) for row in _parse(case))
    return any(_safe(case, order, phases) for phases in product(*events))


def main() -> None:
    """Compare the exact phase solver to the exact direct test; replay minimality."""
    fixed = ((3, 0, 4), (3, 4, 1), (2, 3, 4))
    pilot = 3
    if "--mutate" in argv:
        original = _ladder(pilot)
        damaged = Case(original.width, original.rows, original.edges[1:])
        _require("broken ladder passes", ok=solve(damaged, fixed)[0] is None)
        return
    orders = _orders()
    for m in (pilot, 17, 65):
        case = _ladder(m)
        vertices = frozenset(range(2 * m + 2))
        starts, core = solve(case, fixed)
        _require(
            "tile barrier or support failed", ok=starts is None and core == vertices
        )
        for v in sorted(vertices):
            small = case.induced(vertices - {v})
            _require(
                "one-point deletion still blocks", ok=solve(small, fixed)[0] is not None
            )
        results = tuple(solve(case, order)[0] is not None for order in orders)
        if m == pilot:
            expected = tuple(_direct(case, order) for order in orders)
            _require("direct menu mismatch", ok=results == expected)
        _require("no adaptive repair", ok=any(results))
        stdout.write(f"m={m}: {len(core)} essential, {sum(results)}/36 tiles pass\n")
    if "--grid" in argv:
        grid = _grid(8)
        # Grid symmetry: common 120-degree turn and simultaneous reserve swap.
        reps = (o for o in orders if o[0] == (0, 3, 4))
        _require(
            "angular grid must block", ok=all(solve(grid, o)[0] is None for o in reps)
        )
        stdout.write(f"angular grid: {len(grid.rows)} points; 0/6 orbit tiles pass\n")


if __name__ == "__main__":
    main()
