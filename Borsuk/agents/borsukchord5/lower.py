#!/usr/bin/env python3
"""Compute an exact SAT obstruction on a prefix of one winning mesh."""

from sys import argv, stdout

from borsukpart5.map import _colorable, _distances

from audit import DEEP, SEED, _points

STEP = 10


def _lower(key: int) -> None:
    d = _distances(_points(key, DEEP, SEED)[:1152, :5])
    lo, hi = 750, 1030
    history = []
    best = 0
    while hi - lo > STEP:
        mid = ((lo + hi) // 20) * 10
        status, _, _, _ = _colorable(d, mid, 3500, cap=85000)
        history.append(str(mid) + status)
        if status == "U":
            lo = best = mid
        else:
            hi = mid
    if not best:
        raise ArithmeticError(key)
    stdout.write(f"{key} {best} " + " ".join(history) + "\n")


if __name__ == "__main__":
    _lower(int(argv[1]))
