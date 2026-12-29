"""Optional numerical synthesis. Never used by the exact certificate checkers."""

import json
import sys
from functools import lru_cache
from itertools import permutations
from math import sqrt
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import linprog, minimize
from scipy.spatial import HalfspaceIntersection

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "borsukfive4"))
from check import moments

A = NDArray[np.float64]

X = np.vstack(
    (np.c_[(np.eye(4) - 0.25).cumsum(axis=0)[:3], np.zeros(3)], np.array([0, 0, 0, 0, 1.0])),
)
G = X @ X.T


@lru_cache(maxsize=12)
def terms(S: float) -> tuple[A, A, A]:
    t = 16 * (0.375 - S) / (1 - 8 * (0.375 - S))
    cs = np.array([0.5, -1 / 8, 1 / 16, -5 / 128, 7 / 256, -21 / 1024])
    rem = 1 - sqrt(1 - t) - sum(abs(cs) * t ** np.arange(1, 7))
    inv = (1 - t) ** (-0.5) - sum(abs(cs) * 2 * np.arange(1, 7) * t ** np.arange(6))
    table = moments()
    p = np.array([np.array(b) / n for n, b, d in table]) @ (cs * (t / 4) ** np.arange(1, 7) / 48)
    deficit = np.array([np.array(d) / n for n, b, d in table]) @ (
        -((-t / 4) ** np.arange(1, 7)) / 8
    )
    K, J = np.meshgrid(np.arange(1, 4), np.arange(1, 4), indexing="ij")
    err = np.sqrt(J * (4 - J) / 4) * (np.sqrt(1 / K - 0.25) * rem + t * inv / 4)
    start = np.maximum(0, J + K - 4) / K - J / 4
    return (
        (p + (start + err).ravel()).reshape(-1, 3, 3),
        deficit - (0.375 - S) - t**7 / (32 * (1 - t)),
        err,
    )


LOW = 0.5


def initial(k: int, theta: A) -> A:
    limits = np.vstack(
        (np.c_[-np.eye(4), np.array([0, 0, 0, -LOW])], np.c_[np.eye(4), -np.ones(4)]),
    )
    return np.vstack((limits, (1 - 2 * k) * np.r_[theta[:3], -1.0, theta[3]]))


START = np.array(
    [
        0.44700562,
        0.44573997,
        0.21427203,
        0.00586206,
        0.00178756,
        -0.00375133,
        0.00449385,
        0.00449363,
    ],
)
UNIT = 10**8
SCALE = 10**6


def proposal(s: float) -> tuple[A, A]:
    p, d, _ = terms(s)
    angles = np.arange(0, 8.01, 0.5)
    bounds = np.zeros((3, 3))
    mult = np.zeros((3, 3))
    for j in range(3):
        for k in range(3):
            v = (p[:, j, k, None] - d[:, None] * angles).max(0)
            mult[j, k] = angles[v.argmin()]
            bounds[j, k] = -np.sqrt(2) * v.min()
    coeff = np.floor(bounds * UNIT - 5) / UNIT
    return np.c_[coeff, np.zeros(3), np.full(3, s - 1)], mult


def groups(k: int) -> list[tuple[int, int, list[int]]]:
    pp = {}
    for i in range(4):
        for perm in permutations(range(4)):
            if k and perm[0]:
                continue
            j = perm.index(i)
            if j < i:
                continue
            pp[i, j] = max(pp.get((i, j), []), [*perm, 4])
    return [(i, j, p) for (i, j), p in pp.items()]


INV = np.linalg.inv(G[:3, :3])


def support(s: float, x: A, idx: int) -> tuple[A, A, float]:
    p, d, _ = terms(s)
    f, _ = proposal(s)
    z = x[:3]
    F = -np.sqrt(2) * p
    A0 = F[:, idx]
    A1 = F[:, 0] - A0
    start = np.r_[0.022, 1.8 if idx == 2 else 1.0, f[idx, :3]]

    def vals(v: A) -> tuple[A, A]:
        delta = A0 + v[0] * A1 - v[2:5]
        obj = delta @ z + v[1] * d - 0.25 * np.sum((delta @ INV) * delta, axis=1)
        dv = z - 0.5 * delta @ INV
        grad = np.c_[np.sum(dv * A1, axis=1), d, -dv]
        return obj, grad

    # maximize c*z + worst compensation
    def objective(t: A) -> float:
        return -t[2:5] @ z - t[5]

    init = np.r_[start, vals(start)[0].min()]
    res = minimize(
        objective,
        init,
        method="SLSQP",
        jac=lambda t: np.r_[0.0, 0.0, -z, -1.0],
        bounds=[(0.0, 1.0), (0.0, 5.0)] + [(-1.5, 1.5)] * 4,
        constraints=[
            {
                "type": "ineq",
                "fun": lambda t: vals(t)[0] - t[5],
                "jac": lambda t: np.c_[vals(t)[1], -np.ones(len(d))],
            },
        ],
        options={"maxiter": 30, "ftol": 1.0e-10},
    )
    w = res.x[:5]
    coeff = np.r_[w[2:], 0.0] + 2 * G @ x
    adj = vals(w)[0].min()
    rhs = s - 1 - x @ G @ x + adj
    plane = np.r_[coeff, rhs]
    return np.r_[idx, w, x, adj], plane, plane[:4] @ x + rhs


def build(s: float) -> tuple[A, A]:
    supports = []
    planes = []
    for idx, ys in [
        (
            2,
            [
                [0.654, 0, 0.053, 0.312],
                [0.654, 0.016, 0.018, 0.312],
                [0.674, 0.0, 0.0, 0.31],
                [0.6, 0.02, 0.08, 0.28],
            ],
        ),
        (
            1,
            [
                [0, 0.485, 0.027, 0.237],
                [0, 0.488, 0.027, 0.225],
                [0, 0.498, 0.0, 0.22],
                [0.178, 0.21, 0.22, 0.228],
            ],
        ),
    ]:
        for y in ys:
            h, c, _ = support(s, np.array(y), idx)
            supports.append(h)
            planes.append(c)
    return np.array(supports), np.array(planes)


def ceiling() -> A:
    cuts = []
    for b in [0.15, 0.255, 0.3, 0.32, 0.35, 0.4]:
        u = np.sqrt(1 - b * b / 2)
        cuts.append([0.0, 0.0, b / 2, -u, 0.5 * u - 1])
    return np.array(cuts)


class Circle:
    def __init__(self, s: float):
        self.f, self.prices = proposal(s)
        self.cuts = np.empty((0, 5))
        self.recipes: list[tuple[float, ...]] = []
        self.inside = [np.array([0.05, 0.05, 0.05, 0.2 if not k else -0.2]) for k in (0, 1)]

    def inequalities(self, t: A, k: int, i: int) -> A:
        return initial(k, t[i])

    def pieces(self, k: int, i: int) -> list[A]:
        return [ceiling()] if k and i < 3 else [np.empty((0, 5))]

    def block(self, k: int, i: int, h: A) -> tuple[A, list[A]]:
        vv = []
        hh = []
        for item in self.pieces(k, i):
            planes = np.vstack((h, item))
            z = HalfspaceIntersection(planes, self.inside[k]).intersections
            vv.extend(z)
            hh.extend([planes] * len(z))
        return np.array(vv), hh

    def vertices(self, k: int, t: A) -> list[A]:
        return [
            self.block(k, i, np.vstack((self.inequalities(t, k, i), self.cuts)))[0]
            for i in range(4)
        ]

    def slopes(self, k: int, t: A, trace: bool = False) -> tuple[A, A]:
        blocks = [
            self.block(k, i, np.vstack((self.inequalities(t, k, i), self.cuts))) for i in range(4)
        ]
        zs = [v for v, _ in blocks]
        hs = [v @ X for v in zs]
        qs = [(h * h).sum(1) for h in hs]
        vals = []
        deriv = []
        for i, j, perm in groups(k):
            d = qs[i][:, None] + qs[j] - 2 * hs[i][:, perm] @ hs[j].T
            u, v = np.unravel_index(d.argmax(), d.shape)
            val = np.sqrt(d[u, v])
            delta = (hs[i][u, perm] - hs[j][v]) / val
            D = np.zeros((4, 4))
            for idx, a, w in [(i, u, X[:, perm] @ delta), (j, v, -X @ delta)]:
                z = zs[idx][a]
                h = blocks[idx][1][a]
                active = np.abs(h[:, :4] @ z + h[:, 4]) < 1e-8
                if not active[8]:
                    continue
                B = h[active, :4]
                if len(B) == 4:
                    mult = np.linalg.solve(B.T, w)
                else:
                    mult = np.linalg.lstsq(B.T, w, rcond=None)[0]
                D[idx] += (2 * k - 1) * mult[active[:8].sum()] * np.r_[z[:3], 1.0]
            vals.append(val)
            deriv.append(D.ravel())
            if trace:
                print(k, i, j, round(val, 7), np.round(zs[i][u], 4), np.round(zs[j][v], 4))
        return np.array(vals), np.array(deriv)

    def evaluate(self, t: A, tol: float = 2e-5, trace: bool = False) -> tuple[float, A, A]:
        self.solve(t, tol)
        data = [self.slopes(k, t, trace) for k in (0, 1)]
        values = np.concatenate([a for a, _ in data])
        slopes = np.vstack([b for _, b in data])
        return values.max(), values, slopes

    def maximum(self, k: int, t: A, tol: float = 1e-5, trace: bool = False) -> float:
        for it in range(80):
            z = self.vertices(k, t)
            h = [v @ X for v in z]
            q = [(x * x).sum(1) for x in h]
            dist = []
            for i, j, perm in groups(k):
                d = q[i][:, None] + q[j] - 2 * h[i][:, perm] @ h[j].T
                a, b = np.unravel_index(d.argmax(), d.shape)
                dist.append((float(d[a, b]), i, j, int(a), int(b)))
            dist.sort(reverse=True)
            top = dist[0][0]
            cut = False
            for value, i, j, a, b in dist:
                if value < top - 1e-10:
                    break
                for u, v in [(i, a), (j, b)]:
                    y = z[u][v]
                    scores = self.f[:, :4] @ y + self.f[:, 4] + q[u][v]
                    c = int(scores.argmax())
                    if scores[c] > tol:
                        raw = np.r_[2 * G @ y, -y @ G @ y] + self.f[c]
                        self.cuts = np.vstack((self.cuts, raw))
                        self.recipes.append((c, *y))
                        cut = True
                if cut:
                    break
            if not cut:
                break
        if trace:
            print("kind", k, "cuts", len(self.recipes))
            for value, i, j, a, b in dist[:5]:
                print(round(np.sqrt(value), 7), i, j, np.round(z[i][a], 5), np.round(z[j][b], 5))
        return float(np.sqrt(top))

    def solve(self, t: A, tol: float = 1e-6, trace: bool = False) -> float:
        return max(self.maximum(k, t, tol, trace) for k in (0, 1))


def start() -> A:
    t = np.tile(START[:4], (4, 1))
    t[:, 3] += START[4:]
    return t


def optimize(
    s: float,
    t: A,
    n: int = 22,
    trace: bool = False,
    cuts: A | None = None,
) -> tuple[float, A]:
    body = Circle(s)
    if cuts is not None:
        body.cuts = cuts.copy()
    radius = 0.005
    scales = np.tile([1.5, 1.5, 1.0, 0.65], 4)
    memory = []
    best = 10.0
    for j in range(n):
        score, values, slopes = body.evaluate(t, 8e-6)
        if score < best:
            champion = t.copy()
            best = score
            radius = min(radius * 1.12, 0.01)
        else:
            radius *= 0.62
        memory.append((t.copy(), values, slopes))
        constraints = []
        rhs = []
        for z, v, d in memory[-10:]:
            constraints.append(np.c_[d, -np.ones(len(v))])
            rhs.append(-v + d @ (z - champion).ravel() + 0.5 * np.linalg.norm(z - champion) ** 2)
        result = linprog(
            np.r_[np.zeros(16), 1.0],
            np.vstack(constraints),
            np.concatenate(rhs),
            bounds=[(-radius * r, radius * r) for r in scales] + [(None, None)],
            method="highs-ds",
            options={"threads": 1},
        )
        assert result.success
        t = champion + result.x[:16].reshape(4, 4)
        if trace:
            print(
                j,
                round(score, 7),
                round(best, 7),
                round(result.fun, 7),
                round(radius, 7),
                flush=True,
            )
        if radius < 1e-6:
            break
    body = Circle(s)
    if cuts is not None:
        body.cuts = cuts.copy()
    return body.solve(champion, 2e-6), champion


def test(s: float, trace: bool = False) -> tuple[A, A, A]:
    h, c = build(s)
    t = start()
    v, t = optimize(s, t, 55, cuts=c)
    print(s, round(v, 8), t.round(6).tolist(), flush=True)
    b = Circle(s)
    b.cuts = c
    b.solve(t, 2e-6, trace)
    return t, h, c


def export(s: int, keep: float = 0.999765) -> None:
    t, h, c = test(s / SCALE)
    b = Circle(s / SCALE)
    p = []
    for hrow, f in zip(h, c, strict=True):
        row = [
            round(hrow[0]),
            round(hrow[1] * UNIT),
            round(hrow[2] * UNIT),
            *np.rint(f * UNIT).astype(int).tolist(),
        ]
        row[-1] -= 80
        p.append(row)
    for i in reversed(range(len(p))):
        b = Circle(s / SCALE)
        b.cuts = np.array([row[3:] for j, row in enumerate(p) if j != i]).reshape(-1, 5) / UNIT
        val = b.solve(t, 2e-6)
        print(i, round(val, 8))
        if val < keep:
            p.pop(i)
    b = Circle(s / SCALE)
    b.cuts = np.array([row[3:] for row in p]).reshape(-1, 5) / UNIT
    rating = b.solve(t, 5e-6, True)
    print(s, len(p), len(b.recipes), rating)
    if rating > 0.99979:
        return
    cuts = np.array(b.recipes)
    cuts[:, 1:] *= SCALE
    data = [
        [s, 0, 0, 999800],
        np.rint(b.prices.ravel() * 2).astype(int).tolist(),
        *np.rint(b.f * UNIT).astype(int).tolist(),
        *np.rint(t * UNIT).astype(int).tolist(),
        np.rint(cuts.ravel()).astype(int).tolist(),
        *p,
    ]
    (ROOT / f"candidate-{s}.json").write_text(json.dumps(data, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    export(363000)
