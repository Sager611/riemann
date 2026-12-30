"""Second check: integer homogeneous coordinates, exhaustive graph colouring, no third-party imports."""

import json
from itertools import combinations
from math import isqrt, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("use assertions")
P = tuple[int, ...]


def gram(x: P, y: P) -> int:
    return sum(a * b for a, b in zip(x, y, strict=True))


def det(rows: list[P]) -> int:
    if len(rows) == 1:
        return rows[0][0]
    return sum(
        (-1) ** i * v * det([row[:i] + row[i + 1 :] for row in rows[1:]])
        for i, v in enumerate(rows[0])
    )


def branch(graph: list[int]) -> tuple[bool, int]:
    n = len(graph)
    calls = 0
    used = [0] * 5

    def dfs(mask: int, seen: int) -> bool:
        nonlocal calls
        calls += 1
        if not mask:
            return True
        best = -1
        work = mask
        while work:
            low = work & -work
            i = low.bit_length() - 1
            saturation = sum(int(bool(q & low)) for q in used[:seen])
            if saturation == 5:
                return False
            score = (n + 1) * saturation + (graph[i] & mask).bit_count()
            if score > best:
                best = score
                bit = low
                j = i
            work ^= low
        for c in range(min(5, seen + 1)):
            if used[c] & bit:
                continue
            save = used[c]
            used[c] |= graph[j]
            if dfs(mask ^ bit, max(seen, c + 1)):
                return True
            used[c] = save
        return False

    return dfs((1 << n) - 1, 0), calls


def labels(z: list[P], sol: list[P]) -> list[int]:
    assert len(sol) == 5 and all(len(row) == 5 and all(type(t) is int for t in row) for row in sol)
    out = []
    for pt in z:
        a = sorted((gram(pt, w), c) for c, w in enumerate(sol))
        assert a[-1][0] > a[-2][0]
        out.append(a[-1][1])
    return out


def verify(k: int, row: list, record: list):
    sites, inner, u, v, sol = row
    assert len(sites) == k and k in [4, 5]
    D = 10**12
    M = lcm(D, *(b for pt in sites for _, b in pt))
    p = [tuple(a * (M // b) for a, b in pt) for pt in sites]
    x = p + [tuple(q * (M // D) for q in pt) for pt in inner]
    n = len(x)
    assert all(len(q) == 4 for q in x)
    r = gram(p[0], p[0])
    assert 314 * M * M < 1000 * r < 366 * M * M
    assert all(gram(v, v) == r for v in p)
    assert all(gram(v, v) < r for v in x[k:])
    weights = [(-1) ** i * det([v[: k - 1] for j, v in enumerate(p) if j != i]) for i in range(k)]
    assert min(weights) > 0 or max(weights) < 0
    assert all(gram(tuple(weights), col) == 0 for col in zip(*p, strict=True))
    d = {
        (i, j): gram(x[i], x[i]) + gram(x[j], x[j]) - 2 * gram(x[i], x[j])
        for i, j in combinations(range(n), 2)
    }
    assert max(d.values()) == M * M and min(d.values()) > 0
    opt = d[u, v]
    assert opt * 10**10 > (90358 * M) ** 2
    g = [0] * n
    long = {pair for pair, value in d.items() if value >= opt}
    for i, j in long:
        g[i] |= 1 << j
        g[j] |= 1 << i
    ok, calls = branch(g)
    assert not ok
    hom = [v + (M,) for v in x]
    lab = labels(hom, sol)
    assert max(value for (i, j), value in d.items() if lab[i] == lab[j]) == opt
    tight = [(i, j) for (i, j) in long if lab[i] == lab[j]]
    assert tight == [(u, v)]
    required = set()
    for i, j, w in record:
        y = labels(hom, w)
        assert {(a, b) for a, b in long if y[a] == y[b]} == {(i, j)}
        required.add((i, j))
    touched = {i for pair in required for i in pair}
    assert len(required) == len(record) == 105 and len(touched) == 48
    mask = sum(1 << j for j in touched)
    restricted = [v & mask if i in touched else 0 for i, v in enumerate(g)]
    possible, num = branch(restricted)
    print("induced 48", possible, num, flush=True)
    assert not possible
    print(
        k,
        n,
        len(long),
        isqrt(opt * D**2) // M,
        "DFS",
        calls,
        "essential",
        len(required),
        "touched",
        len(touched),
        "miss",
        set(range(n)) - touched,
        flush=True,
    )
    return hom, g, d, opt


if __name__ == "__main__":
    data = json.loads((ROOT / "hard.json").read_text())
    for k, row in data.items():
        verify(int(k), row, json.loads((ROOT / f"essential{k}.json").read_text()))
