"""Prescribed contacts, numerical maximal growth, exact inward rounding and independent checks."""

import json
import subprocess as sp
import sys
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

ROOT = Path(__file__).resolve().parent
WORK = ROOT / "work"
DATA = ROOT / "data"
WORK.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT.parent / "borsukball4"))
sys.path.insert(0, str(ROOT.parent / "borsukcell5"))
from contact import inv, mul, transpose
from family import family as four

sys.path.insert(0, str(ROOT))
A = NDArray[np.float64]
IntArray = NDArray[np.int64]
Rat = list[list[Q]]
M = 10**7
F = 10**13
RS = [".32", ".33", ".345", ".355", ".363"]
CERTS = sorted((ROOT.parent / "open5b" / "certs").glob("al*.json"))
KINDS = ["regular", "one", "two", "adjacent", "star", "light", "simplex", "thin"] + [
    f"al{i}" for i in range(len(CERTS))
]
assert len(CERTS) == 9


@lru_cache(maxsize=12)
def witness(kind: str) -> tuple[Q, Rat, Rat, list[Q]]:
    doc = json.loads(CERTS[int(kind[2:])].read_text())
    allpts = [[Q(v) for v in row] for row in doc["contacts5"] + doc["x"] + doc["y"]]
    assert len(allpts) == 15 and all(len(p) == 5 and sum(p) == 0 for p in allpts)
    g = mul(allpts, transpose(allpts))
    r = Q(doc["R"])
    assert all(g[i][i] == r for i in range(5))
    assert all(g[i][i] < r for i in range(5, 15))
    assert all(g[i][i] + g[j][j] - 2 * g[i][j] <= 1 for i in range(15) for j in range(i))
    h = inv([p[:4] for p in g[:4]], positive=True)
    b = mul([[-v for v in g[4][:4]]], h)[0] + [Q(1)]
    a = [w / sum(b) for w in b]
    return r, [p[:5] for p in g[:5]], allpts, a


def radius(i: int, j: int) -> Q:
    return witness(KINDS[j])[0] if i == 5 else Q(RS[i])


def geometry(r: Q, kind: str) -> tuple[Rat, list[Q]]:
    if kind.startswith("al"):
        old, ref, _, a = witness(kind)
        assert r <= old
        g = [[v * r / old for v in row] for row in ref]
    elif kind in KINDS[:6]:
        g, _, a = four(str(r), kind)
    else:
        h = Q(1, 4) if kind == "simplex" else Q(1, 100)
        d = Q(8, 3) * r * (1 - h * h)
        e = 2 * r * (1 + h)
        a = [1 / (4 * (1 + h))] * 4 + [h / (1 + h)]
        g = [
            [r if i == j else r - (e if i == 4 or j == 4 else d) / 2 for j in range(5)]
            for i in range(5)
        ]
    assert min(a) > 0 and sum(a) == 1
    assert all(sum(x * y for x, y in zip(row, a, strict=True)) == 0 for row in g)
    assert min(map(min, g)) >= r - Q(1, 2) and all(g[j][j] == r for j in range(len(g)))
    inv([row[:-1] for row in g[:-1]], positive=True)
    return g, a


def frame(g: Rat) -> list[list[int]]:
    e, U = np.linalg.eigh(np.array(g, float))
    return np.rint(F * U[:, 1:] * np.sqrt(e[1:])).astype(np.int64).tolist()


def verify(r: Q, kind: str, basis: list[list[int]], x: IntArray) -> tuple[int, ...]:
    g, a = geometry(r, kind)
    n = len(g) - 1
    assert len(basis) == len(g) and all(len(row) == n for row in basis)
    w = [[Q(q, F) for q in row] for row in basis]
    assert all(sum(v * v for v in row) < 1 for row in w)
    h = inv(w[:-1])
    gram = mul(mul(h, [row[:-1] for row in g[:-1]]), transpose(h))
    assert max(
        sum(abs(v - int(i == j)) for j, v in enumerate(row)) for i, row in enumerate(gram)
    ) < Q(1, 10**9)
    z = mul([[-v / a[-1] for v in a[:-1]]], w[:-1])[0]
    assert sum(abs(v - u) for u, v in zip(z, w[-1], strict=True)) < Q(1, 10**9)
    assert x.dtype == np.int64 and x.shape[1] == 4 and x.min() > -M and x.max() < M
    for row in basis:
        v = np.array([q // 10000 for q in row] + [0] * (4 - n), np.int64)
        diff = x * 100 - v
        assert diff.min() > -1300000000 and diff.max() < 1300000000
        assert (diff * diff).sum(1).max() <= (10**9 - 6) ** 2
    R = isqrt(r.numerator * M * M // r.denominator)
    raw = f"{len(x)} {R}\n" + "".join(" ".join(map(str, row)) + "\n" for row in x)
    ans = sp.run([ROOT / "audit"], input=raw, text=True, capture_output=True, check=True)
    return tuple(map(int, ans.stdout.split()))


def generate(
    i: int, j: int, seed: int, mode: int, n: int
) -> tuple[A, IntArray, list[list[int]], tuple[int, ...]]:
    r, kind = radius(i, j), KINDS[j]
    g, _ = geometry(r, kind)
    W = frame(g)
    core = np.pad(np.array(W) / F, ((0, 0), (0, 5 - len(g))))
    if kind.startswith("al"):
        pts = np.array(witness(kind)[2], float)
        transform = np.linalg.pinv(pts[:5]) @ core
        core = np.vstack((core, pts[5:] @ transform))
        # On scaled variants saturate the ten shrunken rays in order.
        # Unprocessed points remain constraints until their own turn.
        if i != 5:
            for a in range(5, len(core)):
                u = core[a] / np.linalg.norm(core[a])
                others = np.delete(core, a, axis=0)
                c = others @ u
                upper = min(
                    np.sqrt(float(r)),
                    float((c + np.sqrt(c * c + 1 - (others * others).sum(1))).min()),
                )
                assert upper >= np.linalg.norm(core[a]) - 1e-10
                core[a] = upper * u
    np.savetxt(WORK / "core", core * np.sqrt(3), fmt="%.17g")
    sp.run(
        [ROOT / "grow", WORK / "core", WORK / "raw", str(n), str(seed), str(mode), str(float(r))],
        check=True,
    )
    x = np.loadtxt(WORK / "raw") / np.sqrt(3)
    assert x.shape == (n, 4)
    rounded = np.rint(x * (M - 20)).astype(np.int64)
    stats = verify(r, kind, W, rounded)
    return x, rounded, W, stats


def radial(x: A, r: float) -> tuple[float, float, float]:
    # Test all occupied rays against the final finite body. Additional fresh
    # directions measure an upper envelope for unfilled radial room.
    rays = x / np.linalg.norm(x, axis=1)[:, None]
    norm = (x * x).sum(1)
    worst = 0.0
    short = 0.0
    for j in range(0, len(x), 48):
        dot = rays[j : j + 48] @ x.T
        lim = np.minimum(np.sqrt(r), (dot + np.sqrt(dot * dot + 1 - norm)).min(1))
        actual = np.sqrt(norm[j : j + 48])
        worst = max(worst, float((lim - actual).max()))
        short = min(short, float((lim - actual).min()))
    q = np.random.default_rng(515).normal(size=(256, 4))
    q /= np.linalg.norm(q, axis=1)[:, None]
    dots = q @ x.T
    z = np.minimum(np.sqrt(r), (dots + np.sqrt(dots * dots + 1 - norm)).min(1))
    w = np.maximum(0, (dots.max(1) - dots.min(1)))
    assert z.min() >= 1 - np.sqrt(r) - 1e-10
    return worst, short, float(w.min())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    for i, j, seed, mode in [(0, 0, 9, 0), (3, 3, 121, 2), (4, 6, 987, 0), (4, 7, 987, 1)]:
        x, y, W, info = generate(i, j, seed, mode, 8192)
        print(RS[i], KINDS[j], info, radial(x, float(RS[i])), flush=True)
