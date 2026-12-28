#!/usr/bin/env python3
"""Aggregate search output and the two independent calibration models."""

from math import exp, log, sqrt
from pathlib import Path
from sys import stdout

from bodies import RESTRICTED, ROWS

SIX = 6
SEVEN = 7
N = 13824
BASE = 4608
BALL_INDEX = 2
DP = 1000
TARGET = 0.99


def _scores(name: str) -> dict[int, int]:
    values = {}
    for line in Path(name + ".log").read_text().splitlines():
        key, *_, score = map(int, line.split())
        values[key] = score
    return values


def _control() -> tuple[float, float]:
    pairs = []
    for key, known in enumerate((1.0, sqrt(0.96), sqrt(0.30 * (2 + sqrt(2))))):
        data = []
        for line in Path("control.log").read_text().splitlines():
            i, _, _, initial, last = map(int, line.split())
            if i == key:
                data.append((initial if key == BALL_INDEX else last) / DP)
        a, b, c = data
        correction = max(0.0, known - c)
        if key > 0:
            pairs.append(correction)
        stdout.write(
            f"control {key}: {a:.3f} {b:.3f} {c:.3f} known={known:.6f} "
            f"gap={correction:.5f} power={_tail(b, c, 1 / 3):.4f}\n",
        )
    return min(pairs), max(pairs)


def _tail(mid: float, large: float, p: float) -> float:
    return large + max(0.0, large - mid) / (exp(p * log(N / BASE)) - 1)


def _params(m: int, r: float, k: int) -> int:
    shape = m * (m - 1) // 2 - 1 if r < (m - 1) / (2 * m) else 0
    p = min(k, SIX - m - k)
    return shape + k * (m + k - 2) + k * p - p * (p - 1) // 2


def _table() -> None:
    short = _scores("screen") | _scores("mutate")
    mid, deep, other = (_scores(f) for f in ("mid", "deep", "second"))
    lower = {
        int(s.split()[0]): int(s.split()[1]) / DP
        for s in Path("sat.log").read_text().splitlines()
    }
    low, high = _control()
    for i, (m, r, k) in enumerate(ROWS, 1):
        keys = [key for key in deep if key // DP == i]
        j = next(key for key in keys if key in other)
        small = max(short[key] for key in keys) / DP
        med = max(mid[key] for key in keys) / DP
        large = max(deep[key] for key in keys) / DP
        repeat = other[j] / DP
        cap = sqrt((2 + sqrt(2)) * r)
        est = min(cap, _tail(med, large, 1 / 3))
        # Stress the power, the two high-resolution draws, and the known controls.
        base = max(large, repeat)
        fast = min(cap, _tail(med, large, 0.5), large + low, repeat + low)
        slow = min(cap, max(_tail(med, base, 0.25), base + high))
        count = _params(m, r, k) - int(RESTRICTED)
        select = count <= SEVEN and slow <= TARGET
        stdout.write(
            f"{j:5d} {m} {r:.4f} {k} {count:2d} "
            f"{small:.3f} {med:.3f} {large:.3f} {repeat:.3f} "
            f"{est:.3f} {fast:.3f}-{slow:.3f} "
            f"{lower[j]:.3f}-{cap:.5f} {select}\n",
        )


if __name__ == "__main__":
    _table()
