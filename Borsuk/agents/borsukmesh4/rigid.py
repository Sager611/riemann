"""Direct algebraic obstruction check with integer lattice units."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def fixed(points: list[tuple[int, int, int]], unit: int, delta: Q) -> list[int]:
    assert 0 < delta < 1
    assert unit > 0 and unit % 2 == 0
    a2 = (1 - delta) * unit**2 / 4
    h2 = 3 * unit**2 // 4 - a2
    pts = []
    for x, y, t in points:
        assert 2 * t >= -unit and abs(y) <= unit // 2
        w = 3 * unit**2 // 4 - x * x - y * y - t * t - unit * abs(y)
        assert w >= 0
        # sqrt(h²*w) ≥ C + |x|sqrt(a²)
        c = unit**2 // 4 - abs(y) * unit // 2
        z = h2 * w - c * c - x * x * a2
        assert z >= 0 and z * z >= 4 * c * c * x * x * a2
        pts.append((x, y, w, t))
    pts.extend([(0, i * unit // 2, 0, 0) for i in [-1, 1]])
    adj = [0] * len(pts)
    for i, (x, y, w, t) in enumerate(pts):
        for j, (u, v, z, h) in enumerate(pts[:i]):
            r = (x - u) ** 2 + (y - v) ** 2 + (t - h) ** 2 + w + z - unit * unit
            if r >= 0 and r * r >= 4 * w * z:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    return adj


def verify(k: int, r: Q, vals: list[tuple[int, int]]) -> None:
    a = 16 * (Q(3, 8) - r)
    deficit = a / (1 - a / 2)
    g = fixed([(x, 0, t) for x, t in vals], 10**9, deficit)
    n = 3 * k + 1
    assert len(vals) == n
    assert all(
        g[i] >> j & 1 for i, j in combinations(range(n + 2), 2) if j >= n or k <= j - i <= n - k
    )
    assert g[n].bit_count() == n + 1 and g[n + 1].bit_count() == n + 1
    # In any independent set containing i, all vertices are in the next
    # k-1 or previous k-1 positions. Verify all pairs spanning k or more.
    for i in range(n):
        for a in range(k):
            for b in range(k - a, k):
                assert g[(i + a) % n] >> ((i - b) % n) & 1
    assert n > 3 * k
    print(k, r, sum(v.bit_count() for v in g) // 2, "edges; integer PASS")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    for k, r in [(5, Q(".357")), (24, Q(".359028"))]:
        pts = [
            tuple(map(int, u.split())) for u in (ROOT / f"polygon{k}.txt").read_text().splitlines()
        ]
        verify(k, r, pts)
