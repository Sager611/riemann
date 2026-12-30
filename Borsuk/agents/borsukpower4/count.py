"""Count every optimal proper labelling modulo colour permutation by restricted DSATUR."""

import json

from hard import ROOT, geometry, sq


def enumerate_labels(row: list, limit: int = 100000):
    x, edges = geometry(row)
    opt = sq(x[row[2]], x[row[3]])
    n = len(x)
    g = [0] * n
    for d, i, j in edges:
        if d > opt:
            g[i] |= 1 << j
            g[j] |= 1 << i
    used = [0] * 5
    colour = [-1] * n
    visited = 0
    count = 0

    def dfs(mask, seen):
        nonlocal visited, count
        if count >= limit:
            return
        visited += 1
        if mask == 0:
            count += 1
            yield colour.copy()
            return
        best = -1
        m = mask
        while m:
            low = m & -m
            j = low.bit_length() - 1
            sat = sum(bool(z & low) for z in used)
            if sat == 5:
                return
            score = sat * (n + 1) + (mask & g[j]).bit_count()
            if score > best:
                best = score
                bit = low
                pick = j
            m ^= low
        for c in range(min(5, seen + 1)):
            if used[c] & bit:
                continue
            u = used[c]
            colour[pick] = c
            used[c] |= g[pick]
            yield from dfs(mask ^ bit, max(seen, c + 1))
            used[c] = u
            colour[pick] = -1

    yield from dfs((1 << n) - 1, 0)
    print(n, visited, count, flush=True)


if __name__ == "__main__":
    for key, row in json.loads((ROOT / "hard.json").read_text()).items():
        print(key, sum(1 for _ in enumerate_labels(row)))
