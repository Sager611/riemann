"""Candidate construction only. Exact checkers rederive every inequality."""

import contextlib
import io
import json
import sys
import time

import numpy as np
from points import OLD, ROOT, A, P, inputs, model

# isort: split
from bend import BITS, FLAGS, rows
from poly import Pilot
from scipy.optimize import minimize


def normalize(v: A) -> A:
    return v / np.linalg.norm(v, axis=1)[:, None]


def seed(tag: str, mode: str) -> A:
    xs = inputs()[tag]
    _, p, _ = model(xs)
    if mode == "old":
        data = json.loads((OLD / (tag + ".json")).read_text())
        init = np.array(data[4]) / 1e5
        a = np.array(data[2]) / 1e5
        u, _, v = np.linalg.svd(a.T @ p)
        return normalize(init @ u @ v)
    if mode == "raw":
        return normalize(BITS @ (P @ p))
    if mode == "contact":
        return normalize(BITS @ p)
    u, _, v = np.linalg.svd(P @ p, full_matrices=False)
    return normalize(BITS @ u @ v)


class Tube(Pilot):
    def __init__(self, tag: str, w: int, mode: int = 0, coords: list[int] | None = None):
        self.tag = tag
        self.explore = coords is not None
        self.width = w
        self.mode = mode
        self.goal = 0.99982
        self.start = time.monotonic()
        xs = inputs()[tag] if coords is None else coords
        self.r, base, _ = model(xs)
        sites = np.rint(base * 1e5) / 1e5
        self.p = np.vstack((np.zeros(4), sites))
        m = np.floor(np.linalg.eigvalsh(base.T @ P @ base)[0] * 1e6) / 1e6 - 1e-6
        self.m = round(m * 1e6)
        gap = w * 1e-6
        t = np.sqrt(m - 2 * gap)
        diff = (2 * gap) / (np.sqrt(m) + t)
        site = np.sqrt(0.8) * diff + 1e-5
        drift = (0.75 * gap + np.linalg.norm(base.mean(axis=0)) * diff) / t
        bound = np.sqrt(self.r + 0.4 * gap)
        if mode == 0:
            cap = bound**2
            c = 1 - self.r + 0.4 * gap + 2 * bound * (site + drift)
        else:
            cap = (bound + drift) ** 2
            c = (1 + site) ** 2 - self.r + 2 * bound * 1e-5
        self.c = np.array([np.ceil(cap * 1e6 + 1e-4) * 1e-6] + [np.ceil(c * 1e6 + 1e-4) * 1e-6] * 5)
        self.worst = 0.0
        self.count = 0

    def separate(self, vec: A) -> tuple[list[list[list[int]]], list[tuple[int, A, int, A, float]]]:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            cuts, prob = self.run(vec, steps=80)
        line = buf.getvalue().strip().split()
        self.worst = max((q[4] for q in prob), default=float(line[2]))
        self.count += 1
        if not prob and self.worst > 0.999821:
            raise RuntimeError(line)
        return cuts, prob

    def archive(self, vec: A, cuts: list[list[list[int]]]) -> None:
        if self.explore:
            return
        target = ROOT / "cert" / f"{self.tag}.json"
        target.parent.mkdir(exist_ok=True)
        if target.exists() and json.loads(target.read_text())[2] >= self.width:
            return
        data = [
            self.tag,
            inputs()[self.tag],
            self.width,
            self.m,
            self.mode,
            np.rint(self.p[1:] * 1e5).astype(int).tolist(),
            np.rint(self.c[:2] * 1e6).astype(int).tolist(),
            np.rint(vec * 1e5).astype(int).tolist(),
            cuts,
            np.rint(model(inputs()[self.tag])[1] * 1e13).astype(int).tolist(),
        ]
        temp = target.with_suffix(".tmp")
        temp.write_text(json.dumps(data, separators=(",", ":")) + "\n")
        temp.replace(target)


def fit(body: Tube, v: A, steps: int, trace: bool = False) -> tuple[bool, A, float]:
    state = v.copy()
    w = rows(2)
    same = (w @ BITS > 1 - 1e-7).astype(int)
    i, j = np.where(np.triu(same @ same.T > 0, 1))
    a = body.ray(w @ state)
    pairs = w[np.stack((i, j), axis=1)[np.linalg.norm(a[i] - a[j], axis=1) > 0.91]]
    best = 2.0
    for turn in range(steps):
        cuts, problems = body.separate(state)
        if trace:
            print(turn, len(problems), round(body.worst, 7), flush=True)
        if not problems:
            body.archive(state, cuts)
            return True, state, body.worst
        best = min(best, body.worst)
        new = []
        for i, x, j, y, _ in problems:
            coeff = np.zeros((2, 30))
            for k, idx, z in [(0, i, x), (1, j, y)]:
                t = np.linalg.solve(state[FLAGS[idx]].T, z)
                coeff[k, FLAGS[idx]] = np.maximum(t, 0) / t.sum()
            new.append(coeff)
        pairs = np.unique(np.vstack((pairs, new)).round(6), axis=0)
        margin = max(0.00020, 0.004 * 0.8**turn)
        mat = pairs.reshape(-1, 30)

        def loss(v: A, mat: A = mat, state: A = state, margin: float = margin) -> tuple[float, A]:
            d = mat @ v.reshape(30, 4)
            x = body.ray(d)
            s = np.sqrt((x * x).sum(1) / (d * d).sum(1))
            a = x - body.p[(-2 * x @ body.p.T - body.c).argmax(axis=1)]
            delta = x[::2] - x[1::2]
            err = ((delta * delta).sum(1) - (body.goal - margin) ** 2).clip(min=0)
            dx = np.empty_like(x)
            dx[::2] = 4 * err[:, None] * delta
            dx[1::2] = -dx[::2]
            dg = s[:, None] * (dx - a * ((d * dx).sum(axis=1) / (d * a).sum(axis=1))[:, None])
            z = v - state.ravel()
            return float(err @ err + 0.002 * z @ z), (mat.T @ dg).ravel() + 0.004 * z

        sol = minimize(
            loss, state.ravel(), jac=True, method="L-BFGS-B", options={"maxiter": 55, "ftol": 1e-12}
        )
        state = normalize(sol.x.reshape(30, 4))
    return False, state, best


def pilot(tag: str) -> None:
    body = Tube(tag, 500)
    v = seed(tag, "old" if tag.startswith("al_") else "polar")
    start = time.process_time()
    ok, x, worst = fit(body, v, 18)
    print(tag, ok, round(worst, 6), body.count, round(time.process_time() - start, 2), flush=True)
    if not ok:
        np.save(ROOT / (tag + "-pilot.npy"), x)


if __name__ == "__main__":
    for tag in sys.argv[1:]:
        pilot(tag)
