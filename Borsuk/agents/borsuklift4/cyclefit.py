"""Prescribe a single negative directed k-cycle while excluding all shorter obstructions."""

import json

import numpy as np
from scipy.optimize import minimize

from cycles import check
from make import pack
from search import ROOT, WORK, Attack


def construct(k: int):
    data = np.load(WORK / "best-float-axis.npz")
    init = np.r_[data["x"].ravel(), data["w"].ravel()]
    p = data["p"]
    body = Attack([(0, 1)], np.arange(5).reshape(1, 5), False)
    body.init = p
    body.margin = 0.0001
    body.target = 0.951
    w = np.vstack((np.c_[p, np.zeros(4)], [0.0, 0.0, 0.0, 0.6]))
    mat = []
    threshold = []
    for i in range(5):
        for j in range(5):
            if i == j:
                continue
            for b in (0, 1):
                g = np.zeros(len(init))
                g[8 * i + 4 * b : 8 * i + 4 * b + 4] = w[i] - w[j]
                g[40 + i] = 1
                g[40 + j] = -1
                if i < k and (i + 1) % k == j and b == 0:
                    mat.extend([g, -g])
                    threshold.extend([-0.0002, 0.0001])
                else:
                    mat.append(g)
                    threshold.append(0.002)
    mat = np.array(mat)
    threshold = np.array(threshold)
    # Constraint residual for geometry only.
    a, b = np.triu_indices(10, 1)
    pair = (a % 2 == 0) & (b == a + 1)

    def loss(z):
        x = z[:40].reshape(10, 4)
        delta = x[a] - x[b]
        u = (delta * delta).sum(1)
        sq = (x * x).sum(1)
        v = np.maximum(0, u - 1.0 + 0.0001)
        v[pair] += np.minimum(0, u[pair] - 0.951**2)
        d = x[:, None] - w[:4]
        e = np.maximum(0, (d * d).sum(2) - 1 + 0.0001)
        f = np.maximum(0, sq - w[0] @ w[0] + 0.0001)
        h = np.minimum(0, mat @ z - threshold)
        grad = 2 * mat.T @ h
        grad[:40] += 4 * (f[:, None] * x + (e[:, :, None] * d).sum(1)).ravel()
        np.add.at(grad[:40].reshape(-1, 4), a, 4 * v[:, None] * delta)
        np.add.at(grad[:40].reshape(-1, 4), b, -4 * v[:, None] * delta)
        return v @ v + (e * e).sum() + f @ f + h @ h, grad

    for seed in range(12):
        start = init.copy()
        start[:40] += np.random.default_rng(seed).normal(size=40) * seed * 0.015
        res = minimize(
            loss,
            start,
            method="L-BFGS-B",
            jac=True,
            options={"gtol": 1.0e-11, "ftol": 1.0e-20, "maxiter": 1600, "maxcor": 40},
        )
        if res.fun < 1.0e-14:
            row = pack(
                dict(
                    x=res.x[:40].reshape(-1, 4),
                    p=p,
                    r=data["r"],
                    modes=data["modes"],
                    ids=data["ids"],
                    w=res.x[-5:].reshape(1, 5),
                )
            )
            print(k, seed, check(row, k), flush=True)
            return row
    raise RuntimeError(k)


if __name__ == "__main__":
    rows = {k: construct(k) for k in range(2, 6)}
    (ROOT / "cycle.json").write_text(json.dumps(rows, separators=(",", ":")) + "\n")
