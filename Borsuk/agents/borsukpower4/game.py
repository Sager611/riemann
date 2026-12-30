"""Alternating diameter attacks against a growing library of affine responses."""

import json
import sys
import time
from math import isqrt

import numpy as np
from scipy.optimize import minimize as scipy_minimize
from scipy.spatial.distance import pdist

from fit import (
    branch,
    free,
    integer,
    labels,
    lengths,
    pressure,
    sat_init,
    separate,
    solve,
    top,
)
from seed import BANK, GR, ROOT, A, IntArray, crux

GAMES = ROOT / "games"


def satisfy(x: A, k: int):
    # Project all free points radially from the origin. Contacts already fit.
    r = np.dot(x[0], x[0])
    xx = x[k:]
    norm = np.max(np.sum(xx * xx, axis=1))
    inner = x[k:] @ x[:k].T
    q = np.sum(xx * xx, axis=1)[:, None]
    t = min(1.0, np.sqrt(r / norm), 1.0 / np.sqrt(np.max(pdist(xx, "sqeuclidean"))))
    t = min(
        t, float(((inner + np.sqrt(inner * inner + (1 - r) * q)) / np.maximum(q, 1.0e-15)).min())
    )
    return np.vstack((x[:k], (t - 2.0e-8) * xx))


def project(x: A, k: int) -> IntArray:
    return np.rint(satisfy(x, k) * GR).astype(np.int64)


def optimize(
    x: A, k: int, edges: IntArray, goal: float, steps: int = 200, scale: float = 1.0e-8
) -> A:
    n = len(x)
    a, b = np.triu_indices(n, 1)
    i, j = edges.T
    r = x[0] @ x[0]

    def loss(v: A):
        y = np.vstack((x[:k], v.reshape(-1, 4)))
        h = y[a] - y[b]
        u = np.maximum(0, (h * h).sum(1) - 1.0 + scale)
        g = np.maximum(0, (y * y).sum(1) - r + scale)
        e = y[i] - y[j]
        f = np.minimum(0, (e * e).sum(1) - goal * goal)
        grad = 4 * y * g[:, None]
        cost = u @ u + g @ g + f @ f
        for t in range(4):
            grad[:, t] += 4 * (
                np.bincount(a, h[:, t] * u, minlength=n)
                - np.bincount(b, h[:, t] * u, minlength=n)
                + np.bincount(i, e[:, t] * f, minlength=n)
                - np.bincount(j, e[:, t] * f, minlength=n)
            )
        return cost, grad[k:].ravel()

    res = scipy_minimize(
        loss,
        x[k:].ravel(),
        jac=True,
        method="L-BFGS-B",
        options={"gtol": 1.0e-11, "ftol": 1.0e-20, "maxiter": steps, "maxcor": 45},
    )
    return np.vstack((x[:k], res.x.reshape(-1, 4)))


def diagram(x: IntArray, d: IntArray, q: int, y: IntArray, seed: int) -> tuple[int, IntArray, list]:
    best = 10**19
    sol = np.empty((5, 5), np.int64)
    hist = []
    for i in range(7):
        order = np.random.default_rng(seed + i).permutation(len(d))
        lab = y
        if i:
            with sat_init(d[np.ix_(order, order)], q) as sat:
                resp = solve(sat, len(x), 8000)
                assert resp is not None
                lab = resp[np.argsort(order)]
        w, circuit, _ = separate(np.c_[x / GR, np.ones(len(x))], lab)
        if w is not None:
            h = integer(w)
            val = top(d, labels(x, h))
        else:
            if circuit is not None:
                hist.append(circuit)
            val, h = pressure(x, d, lab, q, i, steps=80)
        if val < best:
            best = val
            sol = h
    if best > q:
        mode, h, _more = branch(x, d, q, 60)
        if mode == "ok":
            sol = h
            best = q
    return best, sol, hist


def play(s: str, nsteps: int, seed: int, epsilon: float = 0.002):
    k, _r, x = json.loads((BANK / (s + ".json")).read_text())
    x = np.array(x, float) / GR
    if s.startswith("split"):
        x = np.array(crux(k), float)
    assert len(x) <= 104 and k in (4, 5)
    rng = np.random.default_rng(seed)
    library = []
    active = set()
    history = []
    best = 0
    x.copy()
    tag = f"{s}-{seed}"
    path = GAMES / (tag + ".json")
    begin = time.process_time()
    for iteration in range(nsteps):
        y = project(x, k)
        d = lengths(y)
        lo, lab = free(d)
        hi, h, stress = diagram(y, d, lo, lab, seed + iteration * 17)
        if not iteration or hi > best:
            best = hi
            save = [k, lo, hi, y.tolist(), lab.tolist(), h.tolist()]
        if hi > lo:
            print("gap", tag, iteration, isqrt(lo), isqrt(hi), flush=True)
        library.append(h)
        # Each retained diagram exposes one far pair. Select it on the current
        # cloud, not once for the whole run; revisit all diagrams each turn.
        new = set()
        floor = 2 * GR**2
        for coeff in library:
            a = labels(y, coeff)
            dist = d * (a[:, None] == a)
            i, j = np.unravel_index(dist.argmax(), dist.shape)
            floor = min(floor, int(dist[i, j]))
            new.add((int(i), int(j)))
        history.append([isqrt(lo), isqrt(hi), isqrt(floor), len(new), len(stress)])
        active |= new
        if iteration % 9 == 8:
            active = {pair for pair in active if rng.random() < 0.66} | new
        if hi > 0.95**2 * GR**2:
            print("inspect", tag, flush=True)
            break
        if iteration % 13 == 12 and not s.startswith("split"):
            x[k:] += rng.normal(size=x[k:].shape) * 0.002
        # One alternative forces the whole critical graph, rather than only
        # one witness per retained frame. The library then gets new responses.
        if iteration % 10 == 0 or len(new) < 2:
            i, j = np.where(np.triu(d >= lo, 1))
            focus = np.column_stack((i, j))
        else:
            focus = np.array(sorted(active))
        rate = epsilon * (0.10 ** (iteration / float(nsteps))) if s.startswith("split") else 0.035
        goal = np.sqrt(hi) / GR + rate
        candidate = optimize(x, k, focus, goal, steps=130)
        x = satisfy(candidate, k)
    path.write_text(
        json.dumps([save, history, [h.tolist() for h in library]], separators=(",", ":")) + "\n"
    )
    print(
        tag,
        len(library),
        round(time.process_time() - begin, 3),
        isqrt(best),
        sum(z[4] for z in history),
        flush=True,
    )


if __name__ == "__main__":
    GAMES.mkdir(exist_ok=True)
    for name in sys.argv[1:]:
        play(name, 36, 17)
