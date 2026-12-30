"""Independently verify all intervals and compute guaranteed spreads on each band."""

import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
from time import process_time

import clip
import walk

ROOT = Path(__file__).resolve().parent


def stats(rows):
    boxes = sorted((d - e, d + e) for d, e, _, _ in rows)

    # A centre c and a spread h are good exactly when [c-h,c+h]
    # lies inside the one-dimensional edge interval of a checked cube.
    def covers(a, b, h):
        end = a
        for low, high in boxes:
            if low + h <= end:
                end = max(end, high - h)
        return end >= b

    for a, b, target in [
        (9500000, 9680000, 155),
        (9520000, 9680000, 1933),
        (9600000, 9680000, 5135),
        (9650000, 9680000, 14747),
    ]:
        lo, hi = 0, 100000
        assert covers(a, b, target)
        while hi - lo > 1:
            m = (lo + hi) // 2
            if covers(a, b, m):
                lo = m
            else:
                hi = m
        print(a, b, "tube", lo, flush=True)
    # Exact labelled volume: sorted interval cubes, disjoint first appearance.
    sixvol = 0
    end = -1
    for a, b in boxes:
        if b <= end:
            continue
        sixvol += (b - a) ** 6 - max(0, end - a) ** 6
        end = b
    print("volume", float(Q(sixvol, 10**42)), flush=True)


def main():
    raw = (ROOT / "tiles.json").read_bytes()
    tiles = json.loads(raw)
    for check in [clip.verify, walk.verify]:
        t = process_time()
        for row in tiles:
            check(row)
        print(check.__module__, len(tiles), "CPU", round(process_time() - t, 3), flush=True)
    stats(tiles)
    print(hashlib.sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    main()
