"""Exact slack-simplex certificate for REVIEW_REQUEST.md (Python stdlib only)."""

from fractions import Fraction as F
from math import isqrt

Box = tuple[tuple[F, F], ...]
BUDGET = F(227, 5000)
SHIFT = F(7, 625)
SCALE = 10**8


def sqrt_lo(q: F) -> F:
    return F(isqrt(q.numerator * SCALE**2 // q.denominator), SCALE)


def sqrt_hi(q: F) -> F:
    return sqrt_lo(q) + F(1, SCALE)


def certified(box: Box) -> bool:
    (a0, a1), (b0, b1), (c0, c1) = box
    spare = BUDGET - a0 - b0 - c0
    if spare < 0:
        return True
    a1, b1, c1 = min(a1, a0 + spare), min(b1, b0 + spare), min(c1, c0 + spare)
    p = sqrt_lo((1 - a1) / 4 + b0 + c0)
    off = sqrt_hi(3 * a1 / 4)
    m = p - off
    if m <= 0 or m**2 < 4 * b1:
        return False
    mu = (m - sqrt_lo(m**2 - 4 * b1)) / 2
    if 2 * m - 2 * mu <= 4 * sqrt_hi(5 * c1 / 4):
        return False
    den = (12 * p - 4 * SHIFT) / 5
    if den <= 0:
        return False
    projection = (6 * p - 2 * SHIFT) / 5 - (6 * (spare / 5 + a1 / 2 + (p + off) * mu)) / (5 * den)
    return projection > F(137, 250)  # 0.548 > sqrt(3/10)


def main() -> None:
    stack: list[tuple[Box, int]] = [(((F(0), BUDGET),) * 3, 0)]
    total = max_depth = 0
    while stack:
        box, depth = stack.pop()
        total += 1
        max_depth = max(max_depth, depth)
        if certified(box):
            continue
        if depth == 39:
            raise ValueError(f"Uncertified box: {box}")
        idx = max(range(3), key=lambda i: box[i][1] - box[i][0])
        lo, hi = box[idx]
        mid = (lo + hi) / 2
        stack.append((box[:idx] + ((mid, hi),) + box[idx + 1:], depth + 1))
        stack.append((box[:idx] + ((lo, mid),) + box[idx + 1:], depth + 1))
    print(f"OK: {total} boxes, max depth {max_depth}")


if __name__ == "__main__":
    main()
