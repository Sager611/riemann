"""Fitted classifiers. Final Voronoi, linear and support tests on integer data."""

import subprocess as sp
from math import isqrt

import numpy as np
from scipy.optimize import minimize

from core import DATA, ROOT, WORK, A, IntArray, M
from map import diameters, timing
from sample import Sample, read

RULES = ROOT / "rules"
PILOT = ["3-7-5353-3-16384", "2-2-757-3-16384", "4-6-37-0-8192"]


def encode(line: IntArray) -> str:
    return "".join(map(str, line.tolist()))


def data(s: Sample) -> None:
    (WORK / "lattice").write_text(
        str(s.n) + "\n" + "".join(" ".join(map(str, row)) + "\n" for row in s.x)
    )
    (WORK / "free").write_text(s.labels + "\n")


def supports(s: Sample, gate: int) -> tuple[int, list[list[int]]]:
    fit = sp.run(
        [ROOT / "balls", WORK / "lattice", WORK / "free", "9490", str(gate)],
        capture_output=True,
        text=True,
    )
    if fit.returncode in (7, 8):
        return M * M, []
    fit.check_returncode()
    rows = [list(map(int, line.split())) for line in fit.stdout.splitlines()]
    assert len(rows) == 5 and all(len(row) == row[0] + 1 for row in rows[:4])
    return rows[4][0], [row[1:] for row in rows[:4]]


def assign(x: IntArray, ids: list[list[int]], gate: int) -> IntArray:
    lab = np.full(len(x), 4, np.int64)
    for k, row in enumerate(ids):
        test = lab == 4
        for j in row:
            d = x - x[j]
            test &= (d * d).sum(1) <= (gate * 1000) ** 2
        lab[test] = k
    return lab


def vor(x: IntArray, ids: list[int]) -> IntArray:
    p = x[ids]
    return (2 * (x @ p.T) - (p * p).sum(1)).argmax(1)


def voronoi(s: Sample) -> list[list[int]]:
    x = s.x
    y = np.array(list(map(int, s.labels)))

    def complete(ids: list[int]) -> list[int]:
        while len(ids) < 5:
            d = 4 * M * M
            for i in ids:
                u = x - x[i]
                d = np.minimum(d, (u * u).sum(1))
            ids.append(int(np.argmax(d)))
        return ids

    init = complete(list(range(len(s.basis))))
    centres = []
    for i in range(5):
        ix = np.where(y == i)[0]
        u = x[ix] - x[ix].mean(0)
        centres.append(int(ix[(u * u).sum(1).argmin()]))
    return [init, centres] + [complete([i]) for i in (0, 1, 2, 3, 7, 23)]


def linear(x: IntArray, w: IntArray) -> IntArray:
    assert w.shape == (5, 5) and w.min() >= -(10**8) and w.max() <= 10**8
    return (x @ w[:, :4].T + M * w[:, 4]).argmax(1)


def fitlinear(x: A, y: IntArray) -> A:
    z = np.c_[x, np.ones(len(x))]
    h = np.eye(5)[y]

    def objective(w: A) -> tuple[float, A]:
        a = w.reshape(5, 5)
        score = z @ a.T
        score -= score.max(1, keepdims=True)
        p = np.exp(score)
        total = p.sum(1)
        value = np.log(total).sum() - (h * score).sum() + 0.0005 * (w @ w)
        grad = (p / total[:, None] - h).T @ z
        return float(value), grad.ravel() + 0.001 * w

    res = minimize(objective, np.zeros(25), method="L-BFGS-B", jac=True, options={"maxiter": 55})
    w = res.x.reshape(5, 5)
    return w / np.linalg.norm(w[:, :4], axis=1).mean()


def regular(w: A) -> A:
    q = w[:, :4] - w[:, :4].mean(0)
    u, _, v = np.linalg.svd(q, full_matrices=False)
    return np.c_[u @ v, w[:, 4] - w[:, 4].mean()]


def integer(w: A) -> IntArray:
    return np.rint(w * (10000000 / np.abs(w).max())).astype(np.int64)


def simple(s: Sample) -> None:
    start = timing()
    data(s)
    print(s.name, s.high, flush=True)
    for gate in (int(s.high * 10000) + 1, 9100, 9250, 9400):
        high, ids = supports(s, gate)
        print(
            gate,
            (isqrt(high) + 1) / M,
            list(map(len, ids)),
            sum(map(len, ids)),
            round(timing() - start, 3),
            flush=True,
        )
    sets = voronoi(s)
    w = fitlinear(s.floats, np.array(list(map(int, s.labels))))
    trials = [encode(vor(s.x, ids)) for ids in sets] + [
        encode(linear(s.x, integer(k))) for k in (w, regular(w))
    ]
    values = diameters(s.x, trials)
    print(
        "vor nearest,medoid,far; linear,fan",
        [(isqrt(r[0]) + 1) / M for r in values],
        round(timing() - start, 3),
        flush=True,
    )


if __name__ == "__main__":
    for key in PILOT:
        simple(read(DATA / (key + ".gz")))
