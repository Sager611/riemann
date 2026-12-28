"""Numerical 10-dimensional shape volume (not certification).
Mixture: half uniform cube, half iid exponential(mean .16) truncated at 1.
"""

import sys
from time import process_time

import numpy as np
from points import A, K, P

R_BINS = np.array([0.30922, 0.314, 0.322, 1 / 3, 0.345, 0.355, 0.36, 0.36384, 0.3659])
W_BINS = np.array(
    [0.0, 0.002, 0.01, 0.025, 0.05, 0.075, 0.10, 0.125, 0.15, 0.175, 0.19, 0.2000000001]
)
SCALE = 0.16
C = 1 - np.exp(-1 / SCALE)
LEFT, RIGHT = np.triu_indices(5, 1)


def evaluate(x: A) -> tuple[A, float]:
    z = np.zeros((len(x), 5, 5))
    z[:, LEFT, RIGHT] = x
    z = z + z.transpose(0, 2, 1) + np.eye(5)
    inv = np.linalg.inv(z)
    h = inv.sum(axis=1)
    g = 1 / h.sum(axis=1)
    w = h * g[:, None]
    r = (1 - g) / 2
    mu = w.min(axis=1)
    ok = (r > 0.30922) & (r < 0.3659) & (mu > 0)
    idx = np.flatnonzero(ok)
    valid = np.linalg.eigvalsh(z[idx])[:, 0] > 0
    idx = idx[valid]
    raw = idx.copy()
    # Circumspheres on the four-point faces by Schur complement.
    mask = idx[r[idx] >= K]
    if len(mask):
        v = inv[mask]
        t = h[mask]
        s = t / v.diagonal(axis1=1, axis2=2)
        q = t[:, :, None] - v * s[:, None, :]
        pos = (q + np.eye(5)).min(axis=1) > 0
        S = (1 - 1 / q.sum(axis=1)) / 2
        ok[mask[np.any(pos & (S >= K), axis=1)]] = False
        idx = idx[ok[idx]]
    m = np.linalg.eigvalsh(P @ z[idx] @ P)[:, 1] / 2
    weights = 2 / (1 + np.exp(-x.sum(axis=1) / SCALE) / (C * SCALE) ** 10)
    return np.column_stack((r[idx], mu[idx], m, weights[idx], x[idx])), float(weights[raw].sum())


def bins(data: A, wt: A) -> A:
    return np.histogram2d(data[:, 0], data[:, 1], bins=[R_BINS, W_BINS], weights=wt)[0]


def integrate(n: int, seed: int) -> tuple[A, float]:
    rng = np.random.default_rng(seed)
    kept = []
    raw = 0.0
    for i in range(0, n, 4096):
        x = rng.random((min(4096, n - i), 10))
        x[::2] = -SCALE * np.log1p(-C * x[::2])
        y, w = evaluate(x)
        kept.append(y)
        raw += w / n
    data = np.vstack(kept)
    data[:, 3] /= n
    return data, raw


def profile(n: int, seed: int) -> None:
    start = process_time()
    data, full = integrate(n, seed)
    w = data[:, 3]
    print(seed, len(w), round(process_time() - start, 2), round(float(w.sum()), 8), round(full, 8))
    print("r samples", bins(data, np.ones_like(w)).sum(axis=1).astype(int))
    print("mu samples", bins(data, np.ones_like(w)).sum(axis=0).astype(int))
    print("mu volume", np.round(bins(data, w).sum(axis=0), 9))
    print("m quantiles", np.quantile(data[:, 2], [0.001, 0.01, 0.05, 0.5, 0.95]))


if __name__ == "__main__":
    profile(2 ** int(sys.argv[1]), 408)
