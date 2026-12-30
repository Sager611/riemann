"""Refit failed full-lens cases by a sequential linear programme."""

import json
from fractions import Fraction as Q

import numpy as np
from scipy.optimize import linprog

from audit_rules import apex
from core import DATA, ROOT, A
from outer import DEST, HalfspaceIntersection, one, pdist
from rules import integer
from sample import Sample, read


def pair(s: Sample, w: A, c: int, t: float) -> tuple[float, A]:
    x = s.floats
    xx = (x * x).sum(1)
    r = float(__import__("core").radius(s.i, s.j))
    start = x[np.array(list(map(int, s.labels))) == c].mean(0)
    init = np.vstack((np.eye(4), -np.eye(4)))
    contacts = [j for j in range(5) if j != c]
    planes = np.vstack((np.c_[init, -np.full(8, 0.64)], np.delete(w - w[c], c, axis=0))).tolist()
    for _ in range(130):
        H = np.array(planes)
        hull = HalfspaceIntersection(H, start)
        v = hull.intersections
        ds = pdist(v, "sqeuclidean")
        i = ds.argmax()
        n = len(v)
        ii = int(np.floor((2 * n - 1 - np.sqrt((2 * n - 1) ** 2 - 8 * i)) / 2))
        j = i - (n * ii - (ii + 1) * ii // 2) + ii + 1
        val = np.sqrt(ds[i])
        if val < t - 0.002:
            return val, np.zeros(25)
        progress = False
        for p in (v[ii], v[j]):
            dist = xx - 2 * x @ p + p @ p
            a = int(dist.argmax())
            u = p - x[a]
            if p @ p - r > dist[a] - 1:
                a = -1
                u = p
            bound = r if a == -1 else 1.0
            if u @ u - bound <= 1e-6:
                continue
            u = u * np.sqrt(bound / (u @ u))
            planes.append([*(2 * u), float(-bound - u @ u - (0 if a == -1 else 2 * u @ x[a]))])
            progress = True
        if not progress:
            break
    grad = np.zeros((5, 5))
    delta = (v[ii] - v[j]) / val
    for pos, adv in [(ii, delta), (j, -delta)]:
        keys = hull.dual_facets[pos]
        mult = np.linalg.lstsq(H[keys, :4].T, adv, rcond=None)[0]
        for k, m in zip(keys, mult, strict=True):
            if k >= 8 and k < 12:
                grad[c] += m * np.r_[v[pos], 1.0]
                grad[contacts[k - 8]] -= m * np.r_[v[pos], 1.0]
    return float(val), grad.ravel()


def repair(s: Sample) -> None:
    file = DEST / (s.name + ".json")
    t0, _ = json.loads(file.read_text())
    if t0 <= 9499:
        return
    t = 0.9499
    w = np.array(json.loads((ROOT / "best" / file.name).read_text())[0][0], float) / 1.0e7
    bundle = []
    best = 1.0e10
    size = 0.002
    for trial in range(50):
        pars = [pair(s, w, c, t) for c in range(5)]
        d = max(f for f, g in pars)
        if d < best:
            champion = w.copy()
            size = min(0.004, size * 1.1)
            best = d
        else:
            size *= 0.75
        if d < t:
            z = integer(w)
            try:
                assert apex(z) < Q(9, 64)
                rows = [one(s, c, t, score=z.astype(float)) for c in range(5)]
                (ROOT / "replacement" / file.name).write_text(
                    json.dumps(z.tolist(), separators=(",", ":")) + "\n"
                )
                file.write_text(json.dumps([9499, rows], separators=(",", ":")) + "\n")
                print(s.name, trial, d, "repaired", flush=True)
                return
            except (RuntimeError, AssertionError):
                pass
        for f, g in pars:
            if f > t - 0.002:
                bundle.append((f, g, w.copy()))
        b = bundle[-30:]
        mat = np.array([np.r_[g, -1.0] for f, g, v in b])
        rhs = [
            -f + g @ (v - champion).ravel() + 0.5 * np.linalg.norm(v - champion) ** 2
            for f, g, v in b
        ]
        res = linprog(
            np.r_[np.zeros(25), 1.0],
            mat,
            rhs,
            bounds=[(-size, size)] * 25 + [(None, None)],
            method="highs-ds",
            options={"threads": 1},
        )
        assert res.success
        w = champion + res.x[:25].reshape(5, 5)
    print(s.name, best, "remaining", flush=True)


if __name__ == "__main__":
    (ROOT / "replacement").mkdir(exist_ok=True)
    for path in sorted(DEST.glob("*.json")):
        if json.loads(path.read_text())[0] > 9499:
            repair(read(DATA / (path.stem + ".gz")))
