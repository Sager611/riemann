"""Exact finite positive and negative oracles: real difference constraints for each offset."""

import json
from itertools import product

import numpy as np

from exact import ROOT, Q, Vec, Z, combinations, dist, dot
from oracle import examples
from per_exact import decode
from small import verify

S = 10**9


def cases():
    yield from examples()
    p, x = decode()
    yield "per", p, p + x
    p, x = verify(json.loads((ROOT / "seven.json").read_text()))
    yield "seven", p, p + x


def scores(p: list[Vec], x: list[Vec], tilt: int, slope: Q) -> list[list[Q]]:
    y = [[dot(u, v) for v in p] for u in x]
    for a, b in zip(x, y, strict=True):
        b.append(
            a[3] * slope
            + (
                Q(1 if tilt > 0 else -1, 2 if abs(tilt) <= 4 else 1) * b[(abs(tilt) - 1) % 4]
                if tilt
                else Z
            )
        )
    return y


def check(p: list[Vec], x: list[Vec], t: Q, tilt: int, slope: Q, w: list[int]) -> Q:
    assert len(p) == 4 and len(w) == 5 and abs(tilt) <= 8
    a = scores(p, x, tilt, slope)
    labels = []
    for row in a:
        v = [u + Q(b, S) for u, b in zip(row, w, strict=True)]
        labels.append({i for i in range(5) if v[i] == max(v)})
    high = max(
        (dist(x[i], x[j]) for i, j in combinations(range(len(x)), 2) if labels[i] & labels[j]),
        default=Q(),
    )
    assert high < t * t
    return high


def fit(p: list[Vec], x: list[Vec], threshold: Q, search=None):
    e = [
        (i, j)
        for i, j in combinations(range(len(x)), 2)
        if dist(x[i], x[j]) >= threshold * threshold
    ]
    a = np.array([[float(dot(u, v)) for v in p] for u in x])
    h = np.array([float(v[3]) for v in x])
    ii, jj = np.array(e).T
    if search is None:
        search = product(
            (0, 1, -1, 2, -2, 3, -3, 4, -4), (60, -60, 30, -30, 100, -100, 10, -10, 150, -150)
        )
    for tilt, s in search:
        y = np.c_[
            a,
            h * s / 100
            + (
                (0.5 if abs(tilt) <= 4 else 1.0) * np.sign(tilt) * a[:, (abs(tilt) - 1) % 4]
                if tilt
                else 0
            ),
        ]
        delta = y[:, :, None] - y[:, None, :]
        C = np.maximum(delta[ii], delta[jj])
        for j in range(5):
            C[:, j, j] = -10.0
        w = np.zeros(5)
        for k in range(100):
            m = (w[None, :, None] + C).max(1).min(0)
            if (m - w).min() > 1e-8:
                off = np.rint(w * S).astype(int).tolist()
                d = check(p, x, threshold, tilt, Q(s, 100), off)
                return [tilt, s, off], float(d)
            if (m - w).max() < -1.0e-7:
                break
            w = (m + w) / 2
            w -= w[0]
    return None


if __name__ == "__main__":
    for key, p, x in cases():
        for t in (9500, 9700, 9900, 9999, 10000):
            val = fit(p, x, Q(t, 10000))
            print(key, t, val, flush=True)
            if val:
                break
