"""Numerical discriminator: 21 five-coface cuts, not the full system."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Vec = NDArray[np.float64]
C = 433 / 625 - 1 / 2000
GAMMA = 1 - 2 * C * C
N = 7
TRI = np.array(list(combinations(range(N), 3)), dtype=np.int64)
P = np.array(list(combinations(range(N), 2)), dtype=np.int64)
IDS = np.zeros((len(P), N - 2), dtype=np.int64)
for a, (i, j) in enumerate(P):
    IDS[a] = np.flatnonzero((TRI == i).any(1) & (TRI == j).any(1))
DP = np.eye(N) - 1 / N
REG = DP * np.sqrt(N / (N - 1))
K = len(P) * (N - 2)


def softmax(x: Vec) -> Vec:
    p = np.exp(x - x.max(1, keepdims=True))
    return p / p.sum(1, keepdims=True)


def normalize(x: Vec) -> tuple[Vec, Vec]:
    r = np.linalg.norm(x, axis=1, keepdims=True)
    return x / r, r


def pull(y: Vec, r: Vec, dy: Vec) -> Vec:
    return (dy - (dy * y).sum(1, keepdims=True) * y) / r


def loss(x: Vec, *, regular: bool) -> tuple[float, Vec]:
    u, ru = normalize(x[:49].reshape(N, N) @ DP if not regular else REG)
    b = softmax(x[49 : 49 + K].reshape(len(TRI), 3))
    z, rz = normalize(np.einsum("ij,ijk->ik", b, u[TRI]))
    p = softmax(x[49 + K :].reshape(len(P), N - 2))
    d = (p[:, :, None] * z[IDS]).sum(1)
    vi, vj = P.T
    e = np.maximum(0, (u[vi] * u[vj]).sum(1) + GAMMA)
    h = np.einsum("ik,ijk->ij", z, u[TRI])
    j = np.maximum(0, h - C) + np.minimum(0, h - GAMMA)
    g = np.maximum(0, (d * d).sum(1) - C * C)
    dd = 2 * g[:, None] * d
    dp = np.einsum("ij,ikj->ik", dd, z[IDS])
    dz = np.einsum("ij,ijk->ik", j, u[TRI])
    np.add.at(dz, IDS, p[:, :, None] * dd[:, None, :])
    dz = pull(z, rz, dz)
    db = np.einsum("ik,ijk->ij", dz, u[TRI])
    du = np.zeros_like(u)
    np.add.at(du, TRI, j[:, :, None] * z[:, None, :] + b[:, :, None] * dz[:, None, :])
    np.add.at(du, vi, e[:, None] * u[vj])
    np.add.at(du, vj, e[:, None] * u[vi])
    db = b * (db - (db * b).sum(1, keepdims=True))
    dp = p * (dp - (dp * p).sum(1, keepdims=True))
    val = (np.sum(e * e) + np.sum(j * j) + np.sum(g * g)) / 2
    grad = np.concatenate(((pull(u, ru, du) @ DP if not regular else du * 0).ravel(), db.ravel(), dp.ravel()))
    return float(val), grad


def main() -> None:
    rng = np.random.default_rng(71)
    for it, reg in enumerate([True, True, False]):
        x = np.concatenate((REG.ravel(), rng.normal(0, 0.6, size=K), np.zeros(K)))
        y = minimize(lambda t: loss(t, regular=reg), x, jac=True, method="L-BFGS-B", options={"maxiter": 300, "ftol": 1e-15, "gtol": 1e-10})
        print(f"regular={reg} start={it}: half square loss {y.fun:.9g}, nit={y.nit}", flush=True)
        if y.fun < 1e-17:
            a = y.x
            u, _ = normalize(a[:49].reshape(N, N) @ DP if not reg else REG)
            b = softmax(a[49 : 49 + K].reshape(len(TRI), 3))
            p = softmax(a[49 + K :].reshape(len(P), N - 2))
            z, _ = normalize(np.einsum("ij,ijk->ik", b, u[TRI]))
            h = np.einsum("ik,ijk->ij", z, u[TRI])
            d = (p[:, :, None] * z[IDS]).sum(1)
            active = (u @ u.T)[P[:, 0], P[:, 1]].max()
            print(f"axis max={active:.9f}; singleton triple min/max={h.min():.9f}/{h.max():.9f}; max cut norm={np.linalg.norm(d, axis=1).max():.9f}")
            if reg:
                path = Path(__file__).with_name("triple_rays.json")
                rows = (b * 10**8).round().astype(np.int64).tolist()
                path.write_text(json.dumps(rows, indent=None) + "\n", encoding="utf-8")
                return


if __name__ == "__main__":
    main()
