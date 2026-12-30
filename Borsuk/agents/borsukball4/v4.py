"""Small rational check of the geometry and an exhaustive test of Klein-four actions."""

from fractions import Fraction as Q
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("use assertions")
LO = Q(".31675")
HI = Q(".356022")
A = Q(".526")
S = Q(1, 5)


def verify(low: Q, high: Q, q: Q, u: Q) -> None:
    # Ball, t<=.5 and site constraints, squared with signs.
    assert 0 < u <= Q(1, 2) and q > 0 and low >= A * A + S * S
    assert q * q + Q(1, 4) <= low and u * u + Q(1, 4) <= low
    for extra, scale in [(q * q + Q(1, 4), 2 * q), (u * u + Q(1, 4), 1), (A * A + S * S, 2 * A)]:
        slack = 1 - high - extra
        factor = Q(1) if scale == 2 * q else Q(1, 3) if scale == 1 else Q(1, 9)
        assert slack >= 0 and slack**2 >= factor * high * scale**2
    # Distinct signs at the adverse locations.
    assert Q(1, 4) + q * q + (Q(1, 2) + u) ** 2 + q * Q(".57735026") > 1
    assert Q(1, 4) + A * A + (S + u) ** 2 + A * Q(".57735026") > 1
    assert (q + A) ** 2 + (S + Q(1, 2)) ** 2 > 1 and 3 * Q(".57735026") ** 2 < 1
    print(low, high, "geometry PASS")


def solve() -> None:
    # Enumerate actions of two commuting involutions on 5 labels.
    perm = list(permutations(range(5)))
    ident = perm[0]

    def comp(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
        return tuple(a[i] for i in b)

    inv = [a for a in perm if comp(a, a) == ident]
    reps = []
    for a, b in product(inv, repeat=2):
        if comp(a, b) == comp(b, a):
            reps.append([ident, a, b, comp(a, b)])
    # Orbit reps N+,N−,C+,C−, then M+/- for each nonzero difference.
    count = 0
    for maps in reps:

        def image(
            i: int, lab: int, t: int, maps: list[tuple[int, ...]] = maps
        ) -> tuple[int, int, int]:
            if i < 4:
                return (i, t, maps[t][lab])
            j = (i - 4) // 2 + 1
            return (4 + i % 2, (1 << t) | (1 << (t ^ j)), maps[t][lab])

        def conflict(x: tuple[int, int, int], y: tuple[int, int, int]) -> bool:
            a, i, c = x
            b, j, d = y
            if c != d:
                return False
            if a > b:
                return conflict(y, x)
            if a < 2 and b < 2:
                return a != b and i == j
            if a < 2 and 2 <= b < 4:
                return i == j and a % 2 != b % 2
            if a < 2 and b >= 4:
                return bool(j >> i & 1) and a % 2 != b % 2
            if 2 <= a < 4 and b >= 4:
                return not (j >> i & 1) and a % 2 != b % 2
            return a >= 4 and b >= 4 and i & j == 0

        def extend(ids: list[int], used: list[tuple[int, int, int]]) -> bool:
            if not ids:
                return True
            i = ids[0]
            for label in range(5):
                group = [image(i, label, t) for t in range(4)]
                if any(conflict(x, y) for x in group for y in group + used):
                    continue
                if extend(ids[1:], used + group):
                    return True
            return False

        assert not extend([4, 5, 6, 7, 8, 9, 0, 1, 2, 3], [])
        count += 1
    print(count, "label actions excluded")


if __name__ == "__main__":
    verify(LO, Q(1, 3), Q(".258"), Q(".258"))
    verify(Q(1, 3), HI, Q(".2693496"), Q(".2224568"))
    solve()
