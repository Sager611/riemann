#!/usr/bin/env python3
"""Exact interval certificate, scalar checks and negative controls."""

from fractions import Fraction as Q
from functools import partial
from itertools import product
from sys import stdout

LABELS = 60
PHASE_LIMIT = 120
MAX_DEPTH = 19


class _RejectedError(ValueError):
    """A rational inequality or a coverage check failed."""


def _require(*, test: bool) -> None:
    if not test:
        raise _RejectedError


def _low(r: Q, copies: int) -> None:
    h = Q(".999999")
    m = h * h / (2 * r) - 1
    _require(test=m > Q(".7047") and m * m > Q(".9866") * (1 - m * m))
    for t, limit in enumerate([Q(2, 3), Q(1), Q(1), Q(3, 4)], 1):
        a = Q(6 - t, 5 - t)
        _require(test=max(Q(k * (6 - k), 6) for k in range(t + 1)) == a * limit)
        if t in (2, 3):
            for v in product([Q(0), Q(".9")], *([[Q(0), Q(1)]] * (t - 1))):
                _require(
                    test=sum(x * x for x in v) - sum(v) ** 2 / Q(6) < Q(".9866") * a,
                )
            _require(test=t * (t - 1) <= 4 * a)
    b, w, v0, d, u = map(Q, (".007", ".083", ".0101", ".0036", ".9964"))
    _require(test=1 - 2 * b + 5 * b * b < Q(".9866"))
    n = Q("1.9866")
    _require(test=b * b / 2 < d * d * n and 4 * b * b < v0 * v0 * n)
    _require(test=Q(".0134") < w * w * n * Q(".9866"))
    _require(test=w * w + v0 * v0 + d * d + u * u < 1 and 2 * (1 - u) < Q(".085") ** 2)
    radius = Q(".9985")
    _require(
        test=Q("1.414214") ** 2 > Q(2)
        and r * (1 + radius * radius + Q("1.414214") * radius) < h * h,
    )
    _require(test=copies > LABELS and (copies - 1) * 2 <= PHASE_LIMIT)
    lo, hi = Q(".0257"), Q(".0258")
    _require(test=122 * lo < Q("3.14") < Q(22, 7) < 122 * hi)
    _require(test=2 * Q(".7071") ** 2 < 1)
    _require(test=Q(".7071") * (1 - hi**2 / 2 + lo - hi**3 / 6) > Q(".7249"))
    _require(test=Q(".7249") * u * u - 2 * d - d * d - 2 * v0 * w > Q(".7107"))
    _require(test=2 * r * radius * radius * Q("1.7107") > 1)


def _frame(mass: Q) -> None:
    g = Q(7, 40)
    _require(test=(6 * g - 1) / (1 - 4 * g) <= mass)
    g = 1 / (6 - 2 * mass)
    _require(test=g <= Q(3, 17) and 11 * g <= Q(2) and g <= Q(2, 5))
    _require(test=(1 + g) ** 2 * 5 / 6 < Q("1.074") ** 2)
    _require(test=(1 / Q(".523") - 1) ** 2 < 1 - mass)
    e = Q(".094")
    _require(test=(Q(".537") + Q(".023")) * mass <= e)
    _require(test=Q(".7075") - (1 - g) / 2 + Q(".765") * e <= Q(".368"))
    r = Q(".364")
    _require(test=(Q(".7075") - r) ** 2 <= Q(".368") ** 2 * 12 * r / 5)
    _require(test=Q(".93") ** 2 <= 12 * r / 5)
    _require(test=Q(".765") ** 2 >= Q(".585"))
    _require(test=Q(".5") - Q(".1") / Q("1.53") >= Q(".43"))
    _require(test=Q(".5") / Q(".93") <= Q(".538"))


def _box(t: Q, pivot: Q, height: Q, k: Q, end: Q) -> tuple[int, int]:
    # Separate envelopes on both endpoints. No averaging of u and v.
    def upper(x: Q) -> Q:
        return height - (k if x >= pivot else end) * (x - pivot)

    _require(test=height - end * (Q(5, 6) - pivot) > 0)
    todo = [(Q(0), Q(0), Q(5, 6), 0)]
    count, depth = 0, 0
    while todo:
        a, b, step, level = todo.pop()
        q = a + b + 2 * step
        p = upper(a) * upper(b)
        if (q < t and 2 * (a + step) * (b + step) < (t - q) ** 2) or (
            2 * q / 3 + 10 * p - a * b / (18 * p) < t
        ):
            count += 1
            depth = max(depth, level)
            continue
        _require(test=level < MAX_DEPTH)
        h = step / 2
        for i, j in product(range(2), repeat=2):
            todo.append((a + i * h, b + j * h, h, level + 1))
    return count, depth


def _cover(t: Q, height: Q, omit: int = -1) -> tuple[int, int]:
    start = Q(".43")
    total, depth = 0, 0
    for i in range(4):
        if i == omit:
            continue
        left = Q(".43") + i * Q(".027")
        _require(test=left == start)
        start = left + Q(".027")
        count, d = _box(t, Q(".585"), height, left, start)
        total += count
        depth = max(depth, d)
    _require(test=start == Q(".538"))
    return total, depth


if __name__ == "__main__":
    _low(Q(".2933"), 61)
    _frame(Q(1, 6))
    band = _cover(Q("1.999"), Q(".368"))
    jung = _box(2 * Q(".916") ** 2, Q(0), Q(7, 12), Q(1, 2), Q(1, 2))
    stdout.write(f"(leaves, depth): band {band}; Jung {jung}\n")
    mutations = (
        partial(_low, Q(".294"), 61),
        partial(_low, Q(".2933"), 60),
        partial(_frame, Q(1, 5)),
        partial(_cover, Q("1.999"), Q(".368"), 2),
        partial(_cover, Q("1.999"), Q(".38")),
        partial(_cover, Q("1.96"), Q(".368")),
    )
    for mutate in mutations:
        try:
            mutate()
        except _RejectedError:
            continue
        raise RuntimeError(mutate)
    stdout.write("six mutations rejected\n")
