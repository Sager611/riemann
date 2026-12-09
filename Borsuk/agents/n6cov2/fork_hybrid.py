#!/usr/bin/env python3
"""Outward rational relaxation of mixed F5/F6 designated-fork unions."""

# /// script
# dependencies = ["numpy"]
# ///
from fractions import Fraction as F
from functools import cache
from itertools import product
from sys import argv

from nonpin import g
from pin_frames import BASE, PERMS, Frame, Placement, frame, relative
from unions import Perm, require, sqrt_bounds

type Box = tuple[F, F]
type Profile = tuple[Box, Box, Box, Box]
type Point = tuple[Profile, Profile, Box]
type Copy = tuple[int, Placement]


def exact(n: F | int) -> Box:
    t = F(n)
    return (t, t)


def comp(x: Box) -> Box:
    return 1 - x[1], 1 - x[0]


def dot(x: Profile, y: Profile, p: Perm, b: int) -> F:
    return sum((x[p[j]][b] * y[j][b] for j in range(4)), F(0))


def z_to_y(w: F) -> Box:
    lo, hi = F(1, 24), F(1, 22)
    c = F(1, 64) ** 2 + F(4, 9) ** 2 + (1 - F(1, 64) - F(4, 9)) ** 2
    for _ in range(28):
        m = (lo + hi) / 2
        a = 3 * (F(1, 4) + m / 22 - w / 64)
        if a * a + (1 - a) ** 2 + c < g(m):
            lo = m
        else:
            hi = m
    return lo, hi


def forks() -> tuple[tuple[Point, ...], ...]:
    zero = exact(0)

    def weight(sq: F) -> Box:
        a, b = sqrt_bounds(sq)
        return (1 + a) / 2, (1 + b) / 2

    a6 = weight(F(79, 162))
    b5 = weight(F(31, 64))
    w = weight(F(178, 363))
    h_y = z_to_y(w[0])[0], z_to_y(w[1])[1]
    a_y = (
        3 * (F(1, 4) + h_y[0] / 22 - w[1] / 64),
        3 * (F(1, 4) + h_y[1] / 22 - w[0] / 64),
    )
    return (
        (
            (
                (a6, comp(a6), zero, zero),
                (zero, exact(F(5, 9)), zero, exact(F(4, 9))),
                zero,
            ),
            (
                (zero, zero, exact(F(17, 20)), exact(F(3, 20))),
                (zero, exact(F(9, 20)), exact(F(11, 20)), zero),
                zero,
            ),
        ),
        (
            (
                (b5, comp(b5), zero, zero),
                (zero, exact(F(9, 16)), zero, exact(F(7, 16))),
                zero,
            ),
            (
                (zero, zero, a_y, comp(a_y)),
                (exact(F(1, 64)), exact(F(4, 9)), exact(1 - F(1, 64) - F(4, 9)), zero),
                h_y,
            ),
            (
                (exact(F(1, 3)), exact(F(1, 3)), exact(F(1, 3)), zero),
                (w, zero, zero, comp(w)),
                exact(F(1, 22)),
            ),
        ),
    )


DATA = forks()


@cache
def cross(i: int, j: int, pa: Perm, pc: Perm) -> bool:
    if "--mutate" in argv:
        return True
    return all(
        dot(a, b, pa, 1) + dot(c, d, pc, 1) >= F(1, 4) + h[0] * k[0]
        for (a, c, h), (b, d, k) in product(DATA[i], DATA[j])
    )


def compatible(x: Copy, y: Copy) -> bool:
    i, (a, c) = x
    j, (b, d) = y
    return cross(i, j, relative(a, b), relative(c, d))


def find(ds: tuple[tuple[Copy, ...], ...]) -> tuple[Copy, ...] | None:
    if not ds:
        return ()
    j = min(range(len(ds)), key=lambda i: len(ds[i]))
    rest = ds[:j] + ds[j + 1 :]
    for k in ds[j]:
        ans = find(tuple(tuple(p for p in d if compatible(k, p)) for d in rest))
        if ans is not None:
            return (k, *ans)
    return None


def main() -> None:
    buckets: tuple[Frame, ...] = tuple(
        f for f in product(range(4), (False, True)) if f != frame(BASE)
    )
    for i in range(2):
        ds = tuple(
            tuple(
                (j, p)
                for j, p in product(range(2), product(PERMS, repeat=2))
                if frame(p) == f and compatible((i, BASE), (j, p))
            )
            for f in buckets
        )
        print(f"base family {i}: domains {[len(d) for d in ds]}")
        ans = find(ds)
        require(ans is None, f"candidate union (needs exact signs): {ans}")
    print("exact exclusion even allowing every interval-ambiguous compatibility")


if __name__ == "__main__":
    main()
