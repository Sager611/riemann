"""Falsification controls for both support-mesh checks and the group geometry."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path

import clip
import v4
import walk
from replay import stats

ROOT = Path(__file__).resolve().parent


def main() -> None:
    tiles = json.loads((ROOT / "tiles.json").read_text())
    target = next(c for c in tiles if c[0] == 9600000)
    for name in ["radius", "interface", "truncated", "invalid type", "moved node", "width"]:
        row = deepcopy(target)
        if name == "radius":
            row[0] = 9400000
        if name == "interface":
            row[2][3] += 300000
        if name == "truncated":
            del row[3][:]
        if name == "invalid type":
            row[3][0][0] = 2
        if name == "moved node":
            for n in row[3]:
                n[4] = 1000000
        if name == "width":
            row[1] = 50000
        for verify in (clip.verify, walk.verify):
            try:
                verify(row)
            except AssertionError:
                continue
            raise RuntimeError(f"{name} accepted by {verify.__module__}")
        print(name, "rejected twice", flush=True)
    for corrupted in (tiles[1:], tiles[:-1], tiles[:15] + tiles[18:]):
        try:
            stats(corrupted)
        except AssertionError:
            continue
        raise RuntimeError("missing interval still sufficient")
    for s, q, u in [(".356023", ".2693496", ".2224568"), (".356022", ".26934", ".22245")]:
        try:
            v4.verify(Q(1, 3), Q(s), Q(q), Q(u))
        except AssertionError:
            continue
        raise RuntimeError("broken witness accepted")
    print("three missing-band and two geometry corruptions rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    main()
