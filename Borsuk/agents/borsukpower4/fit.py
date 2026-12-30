"""Candidate diagram search. SAT label warm starts, separation by LP and directed conflicts."""

import json
import sys
import warnings
from math import isqrt
from pathlib import Path

import numpy as np
from pysat.solvers import Cadical153
from scipy.optimize import OptimizeWarning, linprog

from seed import BANK, GR, ROOT, A, IntArray

OUT = ROOT / "results"
L = 10**8
warnings.filterwarnings("ignore", category=OptimizeWarning)


def lengths(x: IntArray) -> IntArray:
    assert x.min() > -640000000 and x.max() < 640000000
    q = (x * x).sum(1)
    return q[:, None] + q - 2 * x @ x.T


def integer(w: A) -> IntArray:
    w = w - w.mean(0)
    assert np.abs(w).max() > 0
    return np.rint(w * (L / np.abs(w).max())).astype(np.int64)


def labels(x: IntArray, w: IntArray) -> IntArray:
    assert x.dtype == w.dtype == np.int64 and w.shape == (5, 5) and w.min() >= -L and w.max() <= L
    return (x @ w[:, :4].T + GR * w[:, 4]).argmax(1)


def top(d: IntArray, y: IntArray) -> int:
    return int(np.max(d * (y[:, None] == y)))


def sep(z: A, y: IntArray, zero: bool = False):
    """Project comparison rows after eliminating a common score."""
    dim = 4 if zero else 5
    i, j = np.where(y[:, None] != np.arange(5))
    diff = np.eye(5)[y[i], :4] - np.eye(5)[j, :4]
    return (diff[:, :, None] * z[i, None, :dim]).reshape(len(i), 4 * dim), i, j


def separate(z: A, y: IntArray, zero: bool = False):
    mat, i, j = sep(z, y, zero)
    m, n = mat.shape
    # Primal max-margin within the cube, HiGHS duals identify inseparable support.
    obj = np.zeros(n + 1)
    obj[-1] = -1
    res = linprog(
        obj,
        A_ub=np.c_[-mat, np.ones(m)],
        b_ub=np.zeros(m),
        bounds=(-1.0, 1.0),
        method="highs-ds",
        options={
            "threads": 1,
            "primal_feasibility_tolerance": 1.0e-9,
            "dual_feasibility_tolerance": 1.0e-9,
        },
    )
    if not res.success:
        raise RuntimeError(res.message)
    w = np.zeros((5, 5))
    w[:4, : 4 if zero else 5] = res.x[:-1].reshape(4, -1)
    pos = np.flatnonzero(res.ineqlin.marginals < -1e-10)
    if -res.fun > 1.0e-9:
        return w, None, float(-res.fun)
    return None, np.c_[i[pos], y[i[pos]], j[pos]], float(-res.fun)


def sat_init(d: IntArray, q: int):
    i, j = np.where(np.triu(d > q, 1))
    v = Cadical153()
    for a in range(len(d)):
        v.add_clause(list(range(5 * a + 1, 5 * a + 6)))
    for a, b in zip(i.tolist(), j.tolist(), strict=True):
        for c in range(1, 6):
            v.add_clause([-5 * a - c, -5 * b - c])
    # Choose representatives from a clique, then fix names of their colours.
    n = len(d)
    score = (d > q).sum(1)
    pool = np.ones(n, dtype=bool)
    for k in range(5):
        if not pool.any():
            break
        a = int(np.argmax(np.where(pool, score, -1)))
        v.add_clause([5 * a + k + 1])
        pool &= d[a] > q
    return v


def solve(v: Cadical153, n: int, limit: int = 3000) -> IntArray | None:
    v.conf_budget(limit)
    result = v.solve_limited()
    if result is None:
        raise TimeoutError("SAT budget")
    if not result:
        return None
    model = set(v.get_model())
    return np.array(
        [next(j for j in range(5) if 5 * i + j + 1 in model) for i in range(n)], np.int64
    )


def free(d: IntArray, low: int = 0):
    vals = np.unique(d)
    a = int(np.searchsorted(vals, low)) - 1
    b = len(vals) - 1
    y = np.zeros(len(d), np.int64)
    while b - a > 1:
        m = (a + b) // 2
        with sat_init(d, int(vals[m])) as v:
            ans = solve(v, len(d), 10000)
        if ans is None:
            a = m
        else:
            b = m
            y = ans
    return int(vals[b]), y


def branch(x: IntArray, d: IntArray, q: int, steps: int, zero: bool = False):
    z = np.c_[x / GR, np.ones(len(x))]
    stress = []
    best = None
    with sat_init(d, q) as v:
        for _ in range(steps):
            y = solve(v, len(d))
            if y is None:
                return "reject", None, stress
            w, c, _ = separate(z, y, zero)
            if w is not None:
                h = integer(w)
                if top(d, labels(x, h)) <= q:
                    return "ok", h, stress
            if c is not None and len(c):
                v.add_clause(list({-5 * int(i) - int(a) - 1 for i, a, j in c}))
                stress.append(c.tolist())
            else:
                v.add_clause([-5 * i - int(a) - 1 for i, a in enumerate(y)])
    return "unknown", best, stress


def means(z: A, y: IntArray) -> A:
    centres = np.stack([z[y == i].mean(0) if np.any(y == i) else z[0] for i in range(5)])
    return np.c_[centres, -(centres * centres).sum(1) / 2]


def pressure(
    x: IntArray,
    d: IntArray,
    y: IntArray,
    q: int,
    seed: int = 0,
    steps: int = 60,
    zero: bool = False,
):
    rng = np.random.default_rng(seed)
    z = np.c_[x / GR, np.ones(len(d))]
    w = means(z[:, :4], y)
    if zero:
        w[:, 4] = 0
    w += rng.normal(size=w.shape) * min(0.03, seed * 0.006)
    if zero:
        w[:, 4] = 0
    best = 10**19
    hh = None
    momentum = np.zeros_like(w)
    i, j = np.where(np.triu(d > q, 1))
    for k in range(steps):
        h = integer(w)
        lab = labels(x, h)
        high = top(d, lab)
        if high < best:
            best = high
            hh = h
        if best <= q:
            break
        active = lab[i] == lab[j]
        if not active.any():
            break
        a = i[active]
        b = j[active]
        u = z @ w.T
        u[np.arange(len(x)), lab] = -1.0e5
        alt = u.argmax(1)
        gap = (z * (w[lab] - w[alt])).sum(1)
        ids = np.where(gap[a] < gap[b], a, b)
        loss = (d[a, b] - q) / 1.0e18 * (gap[ids] + 0.015)
        g = np.zeros_like(w)
        np.add.at(g, lab[ids], loss[:, None] * z[ids])
        np.add.at(g, alt[ids], -loss[:, None] * z[ids])
        if zero:
            g[:, 4] = 0
        momentum = 0.42 * momentum + g / max(1e-12, np.linalg.norm(g))
        w -= 0.08 * (0.025 ** (k / steps)) * momentum
    return best, hh


def minimize(x: IntArray, steps: int = 12, zero: bool = False):
    d = lengths(x)
    q, y = free(d)
    high, h = pressure(x, d, y, q, steps=12, zero=zero)
    status = "free"
    stresses = []
    if high > q:
        action, w, stresses = branch(x, d, q, steps, zero)
        if action == "ok":
            h = w
            high = q
        else:
            status = action
            for seed in range(1, 4):
                val, w = pressure(x, d, y, q, seed, steps=34, zero=zero)
                if val < high:
                    high = val
                    h = w
            for t in (900, 920, 940):
                limit = max(q, (t * 10**6) ** 2)
                if high <= limit:
                    break
                action, w, _s2 = branch(x, d, limit, steps, zero)
                if action == "ok":
                    h = w
                    high = top(d, labels(x, w))
                    break
    assert h is not None and top(d, labels(x, h)) == high
    return [q, y.tolist(), high, h.tolist(), status, stresses]


def run(f: Path) -> None:
    out = OUT / f.name
    if out.exists():
        return
    k, _r, x = json.loads(f.read_text())
    x = np.array(x, dtype=np.int64)
    ans = minimize(x)
    out.write_text(json.dumps(ans, separators=(",", ":")) + "\n")
    print(f.stem, k, isqrt(ans[0]), isqrt(ans[2]) + 1, ans[4], len(ans[5]), flush=True)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    for path in [BANK / (key + ".json") for key in sys.argv[1:]] or sorted(BANK.glob("*.json")):
        try:
            run(path)
        except TimeoutError:
            print("timeout", path.stem, flush=True)
