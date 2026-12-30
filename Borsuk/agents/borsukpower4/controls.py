"""Recheck entire control bank at grid precision. Exact SAT free lower endpoint, explicit affine upper."""

import json
from math import isqrt
from pathlib import Path

import numpy as np
from pysat.solvers import Glucose42

from fit import (
    BANK,
    GR,
    OUT,
    ROOT,
    IntArray,
    branch,
    integer,
    labels,
    lengths,
    pressure,
    separate,
    top,
)

ABL = ROOT / "ablate"


def unsat(n: int, edges: list[tuple[int, int]]) -> bool:
    with Glucose42() as s:
        for i in range(n):
            s.add_clause([c * n + i + 1 for c in range(5)])
        for i, j in edges:
            for c in range(5):
                s.add_clause([-c * n - i - 1, -c * n - j - 1])
        return not s.solve()


def closed(x: IntArray, d: IntArray, w: IntArray) -> int:
    assert x.min() > -GR and x.max() < GR
    assert w.shape == (5, 5) and np.abs(w).max() <= 2 * GR
    scores = x @ w[:, :4].T + GR * w[:, 4]
    winners = scores == scores.max(1, keepdims=True)
    mask = winners @ np.array([1, 2, 4, 8, 16])
    return int(np.max(d * ((mask[:, None] & mask) > 0)))


def contact(x: IntArray, k: int) -> IntArray:
    if k == 5:
        return np.c_[x[:k], np.zeros(5, np.int64)]
    # Fixed positive height. Input contact frame determined by first four points.
    if k == 4:
        v = np.linalg.svd((x[:3] - x[3]) / GR)[2][-1]
    else:
        v = np.linalg.svd((x[:2] - x[2]) / GR)[2][-1]
    if v[int(np.argmax(np.abs(v)))] < 0:
        v = -v
    y = np.rint(v * GR * 0.6).astype(np.int64)
    w = np.vstack((x[:k], y)) if k == 4 else np.vstack((x[:k], y, -y))
    return np.c_[w, np.zeros(5, np.int64)]


def offset(x: IntArray, d: IntArray, k: int, q: int) -> tuple[int, IntArray, int]:
    w = contact(x, k)
    best = orig = closed(x, d, w)
    sol = w.copy()
    # Relaxed disjunctive difference constraints. Stops never certify rejection.
    a = x / GR @ (w[:, :4] / GR).T
    y = a[:, :, None] - a[:, None, :]
    for _ in range(6):
        if best <= q:
            break
        cap = max(q, (q + best * 2) // 3)
        i, j = np.where(np.triu(d > cap, 1))
        C = np.maximum(y[i], y[j])
        for h in range(5):
            C[:, h, h] = -10
        b = np.zeros(5)
        for t in range(36):
            h = (b[None, :, None] + C).max(1).min(0)
            if np.min(h - b) > 1.0e-7:
                break
            if np.max(h - b) < -1.0e-7:
                break
            b = (h + b) / 2
            b -= b[0]
        if np.max(np.abs(b)) > 1.99:
            break
        w[:, 4] = np.rint(b * GR).astype(np.int64)
        val = closed(x, d, w)
        if val >= best:
            break
        best = val
        sol = w.copy()
    return best, sol, orig


def run(f: Path) -> None:
    name = f.stem
    k, _r, x = json.loads(f.read_text())
    x = np.array(x, np.int64)
    d = lengths(x)
    q, y, v, a, _action, stress = json.loads((OUT / f.name).read_text())
    assert q == v == top(d, np.array(y))
    w = np.array(a, np.int64)
    if closed(x, d, w) > q:
        w1, _, _margin = separate(np.c_[x / GR, np.ones(len(x))], labels(x, w))
        assert w1 is not None
        w = integer(w1)
    assert closed(x, d, w) == q, name
    assert unsat(
        len(x), list(zip(*[u.tolist() for u in np.where(np.triu(d >= q, 1))], strict=True))
    )
    z = ABL / f.name
    if not z.exists():
        a1, b1, a0 = offset(x, d, k, q)
        h, u = pressure(x, d, np.array(y), q, steps=22, zero=True)
        if h > q:
            mode, s, _ = branch(x, d, q, 16, True)
            if mode == "ok":
                u = s
        a2 = closed(x, d, u)
        payload = [b1.tolist(), u.tolist(), w.tolist(), [a0, a1, a2, q]]
        z.write_text(json.dumps(payload, separators=(",", ":")) + "\n")
    b, u, v, summary = json.loads(z.read_text())
    b = np.array(b, np.int64)
    u = np.array(u, np.int64)
    w = np.array(v, np.int64)
    assert not np.any(u[:, 4]) and np.array_equal(b[:, :4], contact(x, k)[:, :4])
    assert [closed(x, d, h) for h in [contact(x, k), b, u, w]] == summary and summary[3] == q
    print(name, k, *[isqrt(t) + 1 for t in summary], len(stress), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("use assertions")
    ABL.mkdir(exist_ok=True)
    for f in sorted(BANK.glob("*.json")):
        try:
            run(f)
        except TimeoutError:
            print("timeout", f.stem, flush=True)
