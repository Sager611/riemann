"""Optimize simultaneous prescribed far pairs inside the split triangle geometry."""

import sys
import time

import numpy as np
from scipy.optimize import minimize
from scipy.spatial.distance import pdist, squareform

from fit import sat_init, solve
from seed import WORK, A, crux


def critical(x: A, k: int, low: float = 0.9027927):
    d = squareform(pdist(x))
    i, j = np.where(np.triu(d > low, 1))
    # If two nearly identical copies participate in the same graph,
    # keep the one with the larger minimum critical length.
    edges = list(zip(i.tolist(), j.tolist(), strict=True))

    def impossible(e):
        mat = np.zeros((len(x), len(x)), np.int64)
        for a, b in e:
            mat[a, b] = mat[b, a] = 1
        with sat_init(mat, 0) as v:
            return solve(v, len(x), 500000) is None

    assert impossible(edges)
    for a, b in edges.copy():
        sub = edges.copy()
        sub.remove((a, b))
        if impossible(sub):
            edges = sub
    return np.array(edges)


def best(k: int, extra: bool = False) -> None:
    from north import split

    begin = time.process_time()
    x = split(k) if extra else np.array(crux(k), float)
    r = x[0] @ x[0]
    e = critical(x, k, 0.90357056 if extra else 0.9027927)
    i, j = e.T
    n = len(x)
    a, b = np.triu_indices(n, 1)
    active = b >= k
    a, b = a[active], b[active]
    rim = np.arange(k, n)
    print("k", k, len(e), "edges, rim", len(rim), "near", len(a), flush=True)
    t0 = np.r_[x[k:].ravel(), 0.9027928**2]
    base = np.eye(len(t0))[-1]

    def points(t):
        return np.vstack((x[:k], t[:-1].reshape(-1, 4)))

    def sq(Y):
        return (Y * Y).sum(1)

    def f(t):
        y = points(t)
        return np.r_[sq(y[i] - y[j]) - t[-1], 1.0 - sq(y[a] - y[b]), r - sq(y[rim])]

    def jac(t):
        y = points(t)
        G = np.zeros((len(i) + len(a) + len(rim), 4 * n + 1))
        for axis in range(4):
            rows = np.arange(len(i))
            G[rows, 4 * i + axis] = 2 * (y[i, axis] - y[j, axis])
            G[rows, 4 * j + axis] = -G[rows, 4 * i + axis]
            rows = np.arange(len(a)) + len(i)
            G[rows, 4 * a + axis] = -2 * (y[a, axis] - y[b, axis])
            G[rows, 4 * b + axis] = -G[rows, 4 * a + axis]
            rows = np.arange(len(rim)) + len(i) + len(a)
            G[rows, 4 * rim + axis] = -2 * y[rim, axis]
        G[: len(i), -1] = -1
        return G[:, 4 * k :]

    result = minimize(
        lambda t: -t[-1],
        t0,
        jac=lambda t: -base,
        method="SLSQP",
        constraints={"type": "ineq", "fun": f, "jac": jac},
        options={"ftol": 1.0e-13, "maxiter": 200},
    )
    y = points(result.x)
    d = np.linalg.norm(y[i] - y[j], axis=1)
    print(
        result.message,
        len(e),
        round(time.process_time() - begin, 3),
        result.nit,
        d.min(),
        f(result.x).min(),
        pdist(y).max(),
        sq(y).max(),
        flush=True,
    )
    out = WORK / f"{'north' if extra else 'graph'}{k}.npz"
    assert pdist(y).max() < 1.000000001 and sq(y).max() < r + 1e-9
    np.savez(out, x=y, k=k, e=e, t=result.x[-1], rim=rim, a=a, b=b, dual=result.multipliers)
    if hasattr(result, "multipliers"):
        lam = result.multipliers
        print(
            "dual",
            sum(lam[: len(i)] > 1e-8),
            sum(lam > 1e-8),
            np.max(abs(jac(result.x).T @ lam + base)),
            flush=True,
        )


if __name__ == "__main__":
    for raw in sys.argv[1:]:
        best(int(raw[-1]), raw[0] == "n")
