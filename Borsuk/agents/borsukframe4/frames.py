"""One, two and three orthogonal chords. The outer search never assumes balance of the sites as contacts."""

import json
from time import monotonic

import numpy as np
from paint import ROOT, RS, A, dirs, paint, radii, sample
from scipy.optimize import minimize

SEEDS = [141, 211, 95]


def mid(z: A, k: int) -> A:
    m = np.zeros((k, 4))
    m[np.arange(k)[:, None] != np.arange(4)[None, :]] = z
    return m


def sites(z: A, k: int) -> A:
    m = mid(z, k)
    return np.vstack((m + 0.5 * np.eye(4)[:k], m - 0.5 * np.eye(4)[:k]))


def constraints(z: A, k: int, r: float) -> A:
    m = mid(z, k)
    a, b = np.triu_indices(k, 1)
    d = m[a] - m[b]
    return np.r_[
        r - 0.25 - (m * m).sum(1), 0.5 - (d * d).sum(1) - np.abs(m[a, b]) - np.abs(m[b, a])
    ]


def feasible(z: A, k: int, r: float) -> A:
    if min(constraints(z, k, r)) >= 0:
        return z
    lo, hi = 0.0, 1.0
    for _ in range(34):
        a = (lo + hi) / 2
        if min(constraints(z * a, k, r)) >= 0:
            lo = a
        else:
            hi = a
    return z * lo


def volume(z: A, k: int, r: float) -> float:
    d = dirs(768, 15)
    rad = radii(d, r, sites(z, k))
    width = rad + radii(-d, r, sites(z, k))
    return float((width**4).mean())


def opt(k: int, r: float, rng: np.random.Generator) -> dict[str, A]:
    h = np.sqrt(r - 0.25)
    common = np.tile(np.array([0.0, 0.0, h]), k)
    zero = np.zeros_like(common)

    def draw() -> A:
        x = rng.normal(size=(k, 3))
        return feasible(
            (x * (h * rng.uniform(0.25, 1, (k, 1)) / np.linalg.norm(x, axis=1)[:, None])).ravel(),
            k,
            r,
        )

    random = draw()
    runs = []
    for start in [zero, common * 0.6, random]:
        res = minimize(
            lambda x: -volume(x, k, r),
            start,
            method="SLSQP",
            bounds=[(-h, h)] * (3 * k),
            constraints={"type": "ineq", "fun": lambda x: constraints(x, k, r)},
            options={"maxiter": 30, "ftol": 1e-8},
        )
        runs.append(feasible(res.x, k, r))
    v = max(runs, key=lambda z: volume(z, k, r))

    def score(y: A) -> tuple[int, float]:
        x = sample(sites(y, k), r, 1200)
        return min(paint(x, s, 0.45)[1200][0] for s in SEEDS), volume(y, k, r)

    pool = [zero, common, random, v, draw(), draw()]
    vals = list(map(score, pool))
    for scale in [0.38, 0.18, 0.07, 0.03]:
        j = max(range(len(pool)), key=vals.__getitem__)
        for _ in range(3):
            y = feasible(pool[j] + rng.normal(size=3 * k) * scale * h, k, r)
            vals.append(score(y))
            pool.append(y)
    return dict(
        centre=zero,
        outer=common,
        random=random,
        volume=v,
        tabu=pool[max(range(len(pool)), key=vals.__getitem__)],
    )


def measure(k: int, i: int) -> None:
    output = ROOT / f"c{k}-{i}.json"
    if output.exists():
        return
    r = RS[i]
    start = monotonic()
    pool = opt(k, r, np.random.default_rng(413 + 6 * k + i))
    ans = {}
    for name, z in pool.items():
        p = sites(z, k)
        assert np.min(constraints(z, k, r)) >= -1e-10
        x = sample(p, r, 5000)
        ts = [paint(x, seed, 0.8) for seed in SEEDS[:2]]
        row = [min(y[n][0] for y in ts) for n in (1200, 5000)]
        ans[name] = [z.tolist(), row]
    output.write_text(json.dumps(ans) + "\n")
    print(k, i, [q[1][-1] for q in ans.values()], round(monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    for i in [5, 0, 2, 1, 3, 4]:
        for k in (3, 2, 1):
            measure(k, i)
