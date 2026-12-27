#!/usr/bin/env python3
"""Independent evaluation: direct threshold integers and cone corners."""

from fractions import Fraction as R
from itertools import combinations, pairwise
from math import isqrt
from sys import stdout


class _CertificateError(ArithmeticError):
    """Invalid finite witness."""


def _check(*, condition: bool) -> None:
    if not condition:
        raise _CertificateError


def _graph() -> dict[tuple[int, int], int]:
    # Vertices as nine-bit masks. Edge keys are (vertex, vertex).
    root, other = 31, 481
    all_bits = 511
    degree = 5
    vertices = [v for v in range(all_bits) if v.bit_count() == degree]
    flow = {
        (s, (all_bits ^ s) | 1 << i): 0
        for s in vertices
        for i in range(9)
        if s >> i & 1
    }
    for a in range(1, 4):
        b = a + 4
        circuit = [
            root,
            other,
            (all_bits ^ other) | 1 << b,
            (other ^ 1 << b) | 1 << a,
            (root ^ 1 << a) | 1 << b,
            (all_bits ^ root) | 1 << a,
            root,
        ]
        for x, y in pairwise(circuit):
            flow[x, y] += 1
            flow[y, x] -= 1
    # Tree transport from bottom up, in units 1/21.
    net = {v: (62 if v in (root, other) else -1) for v in vertices}
    queue = [root]
    parent = {root: root}
    for v in queue:
        for i in range(9):
            dest = (all_bits ^ v) | 1 << i
            if (v, dest) in flow and dest not in parent:
                parent[dest] = v
                queue.append(dest)
    _check(condition=set(queue) == set(vertices))
    tree = dict.fromkeys(flow, 0)
    for v in reversed(queue[1:]):
        p = parent[v]
        tree[v, p] = net[v]
        tree[p, v] = -net[v]
        net[p] += net[v]
    _check(condition=net[root] == 0)
    base = 10**6
    return {
        edge: 840 * base**4
        + 840 * c * base**3
        + 420 * c * c * base**2
        + 420 * c**3 * base
        + 315 * c**4
        + 4
        + 40 * tree[edge]
        for edge, c in flow.items()
    }


def _verify(table: dict[tuple[int, int], int]) -> None:
    # Validate just the threshold conditions, ignoring the construction.
    den = 840 * 10**24
    vertices = [sum(1 << j for j in block) for block in combinations(range(9), 5)]
    expected = {(x, y) for x in vertices for y in vertices if (x & y).bit_count() == 1}
    _check(condition=expected == table.keys())
    for x in vertices:
        row = [table[i, j] for i, j in expected if i == x]
        _check(condition=max(abs(z - den) for z in row) * 10**6 <= 4 * den)
        _check(condition=(sum(row) - 3 * den) ** 2 + den**2 < sum(z * z for z in row))
    for (x, y), z in table.items():
        _check(condition=(z * table[y, x] - den**2) * 10**27 >= den**2)


def _sqrt(x: R) -> R:
    scale = 10**18
    return R(isqrt(x.numerator * scale**2 // x.denominator), scale)


def _labels(n: int, optimum: R, m: R) -> int:
    # Enumerate actual subsets and corners rather than size formulas.
    size = n + 1
    ratio = m**2 / (1 - m**2)
    accepted: set[int] = set()
    for mask in range(1, 2**n - 1):
        block = [i for i in range(n) if mask >> i & 1]
        s = n - len(block)
        a = R(s + 1, s)
        found = False
        for corner in range(1 << len(block)):
            k = corner.bit_count()
            if k - R(k * k, size) >= a * ratio:
                found = True
                _check(condition=k == len(block))
        if not found:
            continue
        accepted.add(mask)
        for k in range(len(block)):
            _check(condition=k + R(81, 100) - (k + R(9, 10)) ** 2 / size < a * ratio)
        _check(condition=R(s * (n - s), size) == optimum)
    for x in accepted:
        for y in accepted:
            if x ^ y == 2**n - 1:
                continue
            j, k = x.bit_count(), y.bit_count()
            val = size * (x & y).bit_count() - j * k
            _check(
                condition=val >= 0
                or R(val * val, j * k * (size - j) * (size - k)) <= (m - R(".14")) ** 2,
            )
    return size * len(accepted) // 2


def _packing(n: int, radius: R, step: R, radial: R) -> None:
    optimum = R(n * n // 4, n + 1)
    c2 = optimum / (1 + optimum)
    m = R(999999, 10**6) ** 2 / (2 * radius) - 1
    ratio = m**2 / (1 - m**2)
    labels = _labels(n, optimum, m)
    # Enclose errors directly from the exact ratio. Truncate sqrt toward zero.
    eps = R("1e-18")
    c = _sqrt(c2)
    b = R(".52") * (1 - ratio / optimum)
    _check(condition=1 - 2 * b + 7 * b * b < ratio / optimum)
    w = _sqrt((optimum / ratio - 1) / (1 + ratio)) + eps
    v = _sqrt(6 * optimum * b * b / (1 + ratio)) + eps
    d = _sqrt(c2 * b * b / (1 + ratio)) + eps
    g = 1 - w * w - v * v - d * d
    _check(condition=2 - 2 * _sqrt(g) < R(".07") ** 2)
    _check(
        condition=radius * (1 + radial**2 + 2 * (c + eps) * radial) < R(".999999") ** 2,
    )
    # Check every phase, using sin/cos alternating series on [0,1.5].
    lower = R(1)
    for j in range(1, labels + 1):
        x = j * step
        _check(condition=x < R("1.5"))
        a0, a1 = R(1), x
        cos, sin = a0, a1
        for k in range(1, 8):
            a0 *= -x * x / ((2 * k - 1) * 2 * k)
            a1 *= -x * x / ((2 * k + 1) * 2 * k)
            cos += a0
            sin += a1
        _check(condition=cos > 0 and sin > 0)
        lower = min(lower, c * cos + _sqrt(1 - c2) * sin)
    bound = 2 * radius * radial**2 * (1 + g * lower - 2 * d - d * d - 2 * w * v)
    _check(condition=bound > 1)
    lower_bound = int(bound * 10**6)
    stdout.write(f"n={n}: {labels} labels, cross distance² > {lower_bound}/1000000\n")


if __name__ == "__main__":
    _packing(6, R(".286"), R(".020358"), R(".998990"))
    _packing(7, R(".28182"), R(".004873"), R(".999760"))
    _packing(8, R(".27783"), R(".004072"), R(".999809"))
    witness = _graph()
    _verify(witness)
    key = next(iter(witness))
    for change in (None, 840 * 10**24, witness[key] - 100, witness[key] + 100):
        altered = witness.copy()
        if change is None:
            del altered[key]
        else:
            altered[key] = change
        try:
            _verify(altered)
        except _CertificateError:
            continue
        raise RuntimeError(change)
    stdout.write("126 strict rows, 315 strict products; four mutations rejected\n")
