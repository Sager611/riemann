"""Candidate five-site shapes; squared distances are the ten coordinates."""

import sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "borsukcell5"
sys.path.insert(0, str(OLD))
from contact import gram, inv

A = NDArray[np.float64]
PAIRS = list(combinations(range(5), 2))
DEN = 10**8
P = np.eye(5) - 0.2
K = 0.36384


def exact(xs: list[int]) -> tuple[list[list[F]], list[F], F]:
    assert len(xs) == 10
    a = [[F(i == j) for j in range(5)] for i in range(5)]
    for (i, j), q in zip(PAIRS, xs, strict=True):
        assert type(q) is int and 0 < q <= DEN
        a[i][j] = a[j][i] = 1 - F(q, DEN)
    v = list(map(sum, inv(a, positive=True)))
    assert min(v) > 0
    lam = [x / sum(v) for x in v]
    g = 1 / sum(v)
    return [[(x - g) / 2 for x in row] for row in a], lam, (1 - g) / 2


def model(xs: list[int]) -> tuple[float, A, A]:
    G, weight, r = exact(xs)
    eigen, U = np.linalg.eigh(np.array(G, dtype=float))
    points = U[:, 1:] * np.sqrt(eigen[1:])
    return float(r), points, np.array(weight, dtype=float)


def archive(name: str) -> list[int]:
    g = gram(name)
    return [round(2 * (g[0][0] - g[i][j]) * DEN) for i, j in PAIRS]


def form(name: str, r: float, h: float = 0.0, extra: float = 0.0) -> list[int]:
    if name == "regular":
        q = np.full((5, 5), r * 2.5)
    elif name == "base":
        q = np.full((5, 5), 2 * (r + h * np.sqrt(r)))
        q[:4, :4] = (8 / 3) * (r - h * h)
    elif name == "two":
        q = np.full((5, 5), r * (5 + h) / 2)
        q[0, 1] = q[2, 3] = (1 - h) * q[0, 1]
    elif name == "one":
        q = np.full((5, 5), r * (5 + 3 * h) / (2 + h))
        q[0, 1] = (1 - h) * q[0, 1]
    elif name == "tri":
        q = np.full((5, 5), 2 * (r + h * extra))
        q[:3, :3] = 3 * (r - h * h)
        q[3, 4] = 4 * (r - extra * extra)
    else:
        raise KeyError(name)
    return [round(DEN * q[i, j]) for i, j in PAIRS]


def inputs() -> dict[str, list[int]]:
    return {
        "low": form("regular", 0.31),
        "face": form("base", 0.31, 0.04),
        "triple": form("tri", 0.31, 0.025, 0.32),
        "lower": form("regular", 0.318),
        "near": form("base", 0.321, 0.05),
        "equal": form("regular", 0.324),
        "mild": form("one", 0.33, 0.16),
        "pairs": form("two", 0.337, 0.18),
        "thin": form("base", 0.342, 0.015),
        "reg": form("regular", 0.345),
        "short": form("one", 0.35, 0.61),
        "light": form("base", 0.355, 0.04),
        "flat": form("base", 0.36, 0.002),
        "upper": form("two", 0.366, 0.155),
        **{p.stem: archive(p.stem) for p in sorted(OLD.glob("al*.json"))},
    }


def inspect(tag: str, xs: list[int]) -> None:
    r, p, w = model(xs)
    H = []
    for i in range(5):
        a = np.delete(p, i, axis=0)
        alpha = np.linalg.solve(a @ a.T, np.ones(4))
        h2 = 1 / alpha.sum()
        H.append(r - h2 if min(alpha) >= 0 else 0.0)
    print(
        tag,
        round(r, 8),
        round(w.min(), 6),
        round(np.linalg.eigvalsh(p.T @ p).min(), 5),
        round(max(H), 6),
        flush=True,
    )


if __name__ == "__main__":
    for key, v in inputs().items():
        inspect(key, v)
