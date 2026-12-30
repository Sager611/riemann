"""Shared numeric, graph and receipt access."""

import gzip
import json
from dataclasses import dataclass
from math import isqrt
from pathlib import Path

import numpy as np

from core import DATA, KINDS, A, IntArray, M, radius


@dataclass
class Sample:
    name: str
    i: int
    j: int
    seed: int
    mode: int
    n: int
    basis: list[list[int]]
    x: IntArray
    audit: list[int]
    labels: str
    upper: list[int]
    lower: int
    clique: list[int]

    @property
    def high(self) -> float:
        return (isqrt(self.upper[0]) + 1) / M

    @property
    def low(self) -> float:
        return isqrt(self.lower) / M

    @property
    def floats(self) -> A:
        return self.x / M


def read(path: Path) -> Sample:
    data = json.loads(gzip.decompress(path.read_bytes()))
    data[6] = np.array(data[6], dtype=np.int64)
    s = Sample(path.stem, *data)
    assert s.name == f"{s.i}-{s.j}-{s.seed}-{s.mode}-{s.n}"
    assert s.x.shape == (s.n, 4) and s.x.min() > -M and s.x.max() < M
    return s


def known() -> list[Path]:
    return sorted(DATA.glob("*.gz"))


def hardest() -> dict[tuple[int, int], Sample]:
    winners = {}
    for path in known():
        s = read(path)
        key = (s.i, s.j)
        if key not in winners or s.upper[0] > winners[key].upper[0]:
            winners[key] = s
    return winners


if __name__ == "__main__":
    allcases = hardest()
    print(len(known()), len(allcases))
    for s in sorted(allcases.values(), key=lambda z: -z.high)[:10]:
        print(s.name, KINDS[s.j], round(float(radius(s.i, s.j)), 6), s.low, s.high)
