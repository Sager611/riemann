"""Numerical joint strict-pair search. No convergence assumption."""

import json
import sys
from itertools import product
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent / "borsukcap4"
WORK = ROOT / "work"
WORK.mkdir(exist_ok=True)
A = NDArray[np.float64]
IntArray = NDArray[np.int64]
MODES = list(product(range(5), (1, -1)))
REG = np.array([[1.0, 1.0, 1.0], [1.0, -1.0, -1.0], [-1.0, 1.0, -1.0], [-1.0, -1.0, 1.0]]) / 3


def unit(row: list[int]) -> A:
    u = np.array(row[:3], float) * 1.0e-12
    return np.insert(2 * u, row[3], row[4] * (1 - u @ u)) / (1 + u @ u)


def old(name: str = "ten-0") -> tuple[A, A, A, IntArray]:
    _, ids, rows, biases, r, c = json.loads((OLD / (name + ".json")).read_text())
    p = np.array([unit(u)[:3] for u in c]) * r * 1.0e-12
    x = np.array(
        [np.array(row[:4]) * 1.0e-12 + s * unit(row[4:]) * 0.5 for row in rows for s in (1, -1)]
    )
    return p, x, np.array(biases[:10], float) * 1.0e-12, np.array(ids[:50], int).reshape(10, 5)


def pyramid(r: float, h: float) -> A:
    a = np.sqrt(1 - h * h)
    return np.sqrt(r) * np.array(
        [
            [a, 0.0, -h],
            [-a * 0.5, a * np.sqrt(0.75), -h],
            [-a * 0.5, -a * np.sqrt(0.75), -h],
            [0.0, 0.0, 1.0],
        ]
    )


class Attack:
    def __init__(self, modes: list[tuple[int, int]], ids: IntArray, adaptive: bool = True):
        self.adaptive = adaptive
        self.modes = modes
        self.ids = ids
        n = self.n = 2 * (int(ids.max()) + 1)
        self.i, self.j = np.triu_indices(n, 1)
        self.a, self.b = np.triu_indices(4, 1)
        self.pair = (self.i % 2 == 0) & (self.j == self.i + 1)
        self.low = 0.317
        self.high = 0.362
        self.minweight = 0.004
        self.margin = 0.00007
        self.target = 0.95
        self.alpha = 1.0
        self.rate = 0.6
        m = len(modes)
        self.m = m
        # The 10 incidences within each frame are flattened, one per endpoint.
        self.row = (ids[:, :, None] * 2 + np.arange(2)).reshape(m, 10)
        self.owner = np.arange(10) // 2
        self.pick = np.array([max(i - 1, 0) for i, s in modes])
        self.coeff = np.array([float(i != 0) for i, s in modes])
        self.sign = np.array([s for i, s in modes])
        self.rr = np.arange(m)[:, None, None]
        self.cc = np.arange(5)[None, None, :]
        self.mix = np.zeros((m, 5, 4))
        self.mix[:, :4] = np.eye(4)
        self.mix[np.arange(m), 4, self.pick] = self.coeff
        self.height = np.zeros((m, 5))
        self.height[:, 4] = self.sign
        for i, (index, sign) in enumerate(modes):
            if index < 0:
                self.mix[i] = 0
                self.mix[i, :3] = np.delete(np.eye(4), -index - 1, axis=0)
                self.height[i, 3:] = [1, -1]

    def encode(self, x: A, w: A, p: A) -> A:
        self.init = p.copy()
        z = np.r_[x.ravel(), w.ravel()]
        if not self.adaptive:
            return z
        return np.r_[
            z,
            p.ravel(),
            p[0] @ p[0],
            np.linalg.solve(np.vstack((p.T, np.ones(4))), [0.0, 0.0, 0.0, 1.0]),
        ]

    def decode(self, z: A) -> tuple[A, A, A, float, A]:
        x = z[: 4 * self.n].reshape(self.n, 4)
        scores = z[4 * self.n : 4 * self.n + 5 * self.m].reshape(self.m, 5)
        if self.adaptive:
            return x, scores, z[-17:-5].reshape(4, 3), float(z[-5]), z[-4:]
        return x, scores, self.init, float(self.init[0] @ self.init[0]), np.ones(4) * 0.25

    def loss(self, z: A) -> tuple[float, A]:
        x, off, p, r, lam = self.decode(z)
        m = self.margin
        u = x[self.i] - x[self.j]
        geo = (u * u).sum(1)
        g = np.maximum(0, geo - 1 + m)
        g[self.pair] += np.minimum(0, geo[self.pair] - self.target**2 - m)
        xx = (x * x).sum(1)
        d = x[:, None, :3] - p
        b = np.maximum(0, xx - r + m)
        c = np.maximum(0, (d * d).sum(2) + x[:, 3, None] ** 2 - 1 + m)
        val = g @ g + b @ b + (c * c).sum()
        # Pairwise squared-distance penalties.
        h = 4 * g[:, None] * u
        gx = 4 * (b + c.sum(1))[:, None] * x
        gx[:, :3] -= 4 * c @ p
        gp = 4 * (c[:, :, None] * (-d)).sum(0)
        for j in range(4):
            gx[:, j] += np.bincount(self.i, h[:, j], minlength=self.n) - np.bincount(
                self.j, h[:, j], minlength=self.n
            )
        v = np.zeros((self.m, 5, 4))
        v[:, :, :3] = self.mix @ p
        v[:, :, 3] = self.rate * self.height
        obs = x[self.row]
        scores = obs @ v.transpose(0, 2, 1) + off[:, None, :]
        h = np.maximum(0, scores - scores[:, np.arange(10), self.owner, None] + m)
        h[:, np.arange(10), self.owner] = 0
        val += (h * h).sum()
        h *= 2
        h[:, np.arange(10), self.owner] = -h.sum(2)
        gs = h.sum(1)
        hx = h @ v
        for j in range(4):
            gx[:, j] += np.bincount(self.row.ravel(), hx[:, :, j].ravel(), minlength=self.n)
        if not self.adaptive:
            return float(val), np.r_[gx.ravel(), gs.ravel()]
        vgrad = h.transpose(0, 2, 1) @ obs
        gp += (self.mix.transpose(0, 2, 1) @ vgrad[:, :, :3]).sum(0)
        normal = (p * p).sum(1) - r
        pp = p[self.a] - p[self.b]
        gc = np.maximum(0, (pp * pp).sum(1) - 1 + m)
        gr = max(0, r - self.high) + min(0, r - self.low)
        gl = np.minimum(0, lam - self.minweight)
        mid = lam @ p
        mean = lam.sum() - 1
        val += normal @ normal + gc @ gc + gr**2 + gl @ gl + mid @ mid + mean**2
        gp += 4 * p * normal[:, None] + 2 * lam[:, None] * mid
        np.add.at(gp, self.a, 4 * gc[:, None] * pp)
        np.add.at(gp, self.b, -4 * gc[:, None] * pp)
        return float(val), np.r_[
            gx.ravel(),
            gs.ravel(),
            gp.ravel(),
            2 * (gr - normal.sum() - b.sum()),
            2 * (gl + p @ mid + mean),
        ]

    def fit(self, z: A, steps: int = 2000) -> tuple[float, A]:
        result = minimize(
            self.loss,
            z,
            jac=True,
            method="L-BFGS-B",
            options={"ftol": 1.0e-19, "gtol": 1.0e-12, "maxiter": steps, "maxcor": 60},
        )
        return float(result.fun), result.x


def explore(tag: str, mode: str, seed: int, source: str = "ten-0", target: float = 0.95):
    p, x, w, ids = old(source)
    if mode == "all":
        ids = np.arange(50).reshape(10, 5)
    elif mode == "sep":
        ids = ids.copy()
        for i in range(4):
            for j in range(2):
                k = 2 * (i + 1) + j
                ids[k, i] = ids.max() + 1
    elif mode == "shared":
        pass
    elif mode == "axis":
        ids = ids[:1]
    elif mode == "lift":
        ids = ids[2:3]
    else:
        raise ValueError(mode)
    original = old(source)[3]
    select = [2] if mode == "lift" else list(range(len(ids)))
    active = sorted(set(ids.ravel()))
    ids = np.searchsorted(active, ids)
    y = np.zeros((len(active), 2, 4))
    for k, j in enumerate(select):
        for i in range(5):
            y[ids[k, i]] = x.reshape(-1, 2, 4)[original[j, i]]
    body = Attack([MODES[j] for j in select], ids, adaptive=tag.startswith("float"))
    if tag.startswith("reg"):
        p = REG * np.sqrt(3 * float(tag[3:]))
    if tag == "light":
        p = pyramid(0.3333, 0.016)
    if tag.startswith("float") and tag != "float":
        t = float(tag[5:])
        body.low = t - 0.0004
        body.high = t + 0.0004
    rng = np.random.default_rng(seed)
    q = body.encode(y.reshape(-1, 4) + rng.normal(size=(body.n, 4)) * 0.01 * seed, w[select], p)
    body.target = target
    result, v = body.fit(q)
    print(tag, mode, seed, source, target, round(result, 13), body.decode(v)[3], flush=True)
    file = WORK / f"{tag}_{mode}_{seed}_{source}_{target}.npz"
    np.savez(file, z=v, ids=ids, select=select, p=p)
    return result, v, body


if __name__ == "__main__":
    for tag in sys.argv[1:]:
        for mode in ("axis", "lift", "shared", "sep", "all"):
            for j in range(3):
                result, _, _ = explore(tag, mode, j)
                if result < 1.0e-15:
                    break
