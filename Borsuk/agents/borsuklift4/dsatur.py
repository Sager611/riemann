"""Independent finite optimum lower bound. No SAT package. Exhaustive restricted-growth colouring."""

import json
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from time import process_time

from cycles import ROOT, Vec, decode


def d2(a: Vec, b: Vec) -> Q:
    return sum(((u - v) ** 2 for u, v in zip(a, b, strict=True)), Q(0))


def possible(edges: list[int], n: int) -> tuple[bool, int]:
    group = [0] * 5
    used = [0] * 5
    calls = 0

    def dfs(unused: int) -> bool:
        nonlocal calls
        calls += 1
        if not unused:
            return True
        best = -1
        pos = -1
        mask = unused
        while mask:
            bit = mask & -mask
            i = bit.bit_length() - 1
            near = sum(1 for c in range(5) if used[c] & bit)
            if near == 5:
                return False
            score = (n + 1) * near + (edges[i] & unused).bit_count()
            if score > best:
                pos = i
                best = score
            mask ^= bit
        bit = 1 << pos
        for c in range(5):
            if bit & used[c]:
                continue
            u = used[c]
            group[c] |= bit
            used[c] |= edges[pos]
            if dfs(unused ^ bit):
                return True
            used[c] = u
            group[c] ^= bit
            if group[c] == 0:
                break
        return False

    return dfs((1 << n) - 1), calls


def audit(row: list, record: list):
    p, x = decode(row)
    x = p + x
    n = len(x)
    a, u, v, _ = record
    assert len(a) == n and set(a) <= set(range(5)) and 0 <= u < v < n
    bound = d2(x[u], x[v])
    edges = [0] * n
    for i, j in combinations(range(n), 2):
        d = d2(x[i], x[j])
        if d >= bound:
            edges[i] |= 1 << j
            edges[j] |= 1 << i
        if d > bound:
            assert a[i] != a[j]
    ok, calls = possible(edges, n)
    assert not ok
    return isqrt(bound.numerator * 10**14 // bound.denominator), calls


if __name__ == "__main__":
    start = process_time()
    ans = json.loads((ROOT / "free.json").read_text())
    for name, row in json.loads((ROOT / "tests.json").read_text()).items():
        print(name, *audit(row, ans[name]), flush=True)
    print("CPU", process_time() - start)
