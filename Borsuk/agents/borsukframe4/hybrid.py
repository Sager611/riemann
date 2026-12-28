"""Search compatible completions of selected contact data, not a coverage proof."""

import json
import sys
from math import sqrt
from time import monotonic

import numpy as np
from paint import ROOT, RS, SCALE, A, dirs, paint, radii
from scipy.optimize import brentq

NAMES = ["H1BB", "H2B", "H3B", "H3P", "H4", "all"]
Case = tuple[A, A, A, float]


def shape(p: A) -> A:
    w = np.linalg.lstsq(np.vstack((p.T, np.ones(len(p)))), np.r_[np.zeros(4), 1.0], rcond=None)[0]
    assert np.min(w) > 1e-8 and np.linalg.norm(w @ p) < 1e-7
    return p[np.argsort(-w.round(10))]


def rows(n: int, r: float, g: np.random.Generator) -> dict[str, A]:
    ans = {}

    def add(name: str, h: A) -> None:
        z, q = np.linalg.eigh(h)
        if abs(z[0]) > 1e-8 or z[1] < 1e-8 or np.min(q[:, 0] / q[:, 0].sum()) <= 1e-6:
            return
        assert np.min(h) >= r - 0.5 - 1e-9
        p = np.zeros((n, 4))
        p[:, : n - 1] = q[:, 1:] * np.sqrt(z[1:])
        ans[name] = shape(p)

    eye = np.eye(n)
    add("regular", r * n / (n - 1) * (eye - 1 / n))
    for pairs in (1, 2):

        def base(d: float) -> float:
            w = n - 2 * pairs + 2 * pairs / (1 + d)
            return 2 * r * w / (w - 1)

        d = 0.985
        if base(d) > 1:
            d = 0.995 * brentq(lambda z: base(z) - 1, 0.0, d)
        a = 1 - eye
        for j in range(pairs):
            a[2 * j, 2 * j + 1] = a[2 * j + 1, 2 * j] = 1 - d
        add(f"short{pairs}", r - base(d) * a / 2)
    for h in [max(0.004, sqrt(max(0.0, r - (n - 2) / (2 * (n - 1)))) + 0.0004), sqrt(r) * 0.19]:
        a = np.full((n, n), -sqrt(r) * h)
        a[:-1, :-1] = (r - h * h) * (n - 1) / (n - 2) * (np.eye(n - 1) - 1 / (n - 1)) + h * h
        a[-1, -1] = r
        if np.min(a) >= r - 0.5:
            add("light" + str(len(ans)), a)
    # Explore unit-diameter facets of the shape space. Pick a deficit direction
    # then solve 1^T(I+tD)^-1 1=1/(1-2r) on its decreasing positive branch.
    for j in range(80):
        a = np.triu(g.exponential(size=(n, n)) ** 1.45, 1)
        a[g.random(size=(n, n)) < 0.32] = 0
        if a.max() == 0:
            continue
        a = (a + a.T) / a.max()
        a /= np.max(np.abs(np.linalg.eigvalsh(a)))

        def target(t: float, a: A = a) -> float:
            return float(np.linalg.solve(eye + t * a, np.ones(n)).sum() - 1 / (1 - 2 * r))

        for end in [0.35, 0.58, 0.76, 0.9]:
            if target(end) < 0:
                t = brentq(target, 0.0, end)
                add("facet" + str(j), 0.5 * (eye + t * a - (1 - 2 * r)))
                break
        if len(ans) >= 15:
            break
    return ans


def basis(a: A) -> A:
    _, _, q = np.linalg.svd(a, full_matrices=True)
    return q


def constraint(p: A, z: A, r: float) -> bool:
    return bool(
        (z * z).sum(1).max() <= r + 2e-10
        and ((z[:, None] - np.vstack((p, z))) ** 2).sum(2).max() <= 1 + 2e-10
    )


def bodies(p: A, r: float, f: str, g: np.random.Generator) -> list[Case]:
    n = len(p)
    h = sqrt(r - 0.25)
    if f in ("H4", "all"):
        return [(p, p[:4] if f == "H4" else p, np.empty((0, 4)), 0.0)]
    out = []
    k = int(f[1])
    v = basis(p[:k] if k < 3 else p[1:3] - p[0])
    a = p @ v.T
    if f == "H1BB":
        # Two directions in p-perp, with first axis perpendicular to second midpoint.
        for _ in range(36):
            q = np.linalg.qr(g.normal(size=(3, 3)))[0]
            t = a.copy()
            t[:, 1:] = t[:, 1:] @ q
            for b in (0.0, 0.21, 0.6, 0.98):
                m = g.normal(size=(2, 4))
                m[0, 1] = m[1, 1] = m[1, 2] = 0
                m *= b * h / np.linalg.norm(m, axis=1)[:, None]
                axes = 0.5 * np.eye(4)[1:3]
                pair = np.vstack((m + axes, m - axes))
                if constraint(t, pair, r):
                    out.append((t, np.vstack((t[:k], pair)), np.empty((0, 4)), 0.0))
        return out
    # Common frame: first two coordinates along selected span or differences.
    for j in range(48):
        angle = 2 * np.pi * (g.random() + j) / 48
        if f == "H3P" and j < n:
            angle = float(np.arctan2(a[j, 3], a[j, 2]))
        c, s = np.cos(angle), np.sin(angle)
        t = a.copy()
        t[:, 2:] = t[:, 2:] @ np.array([[c, -s], [s, c]])
        if f == "H3P":
            lower = max(0.5, float(np.linalg.norm(t[:, 2:], axis=1).max()))
            for B in (lower, sqrt(r), g.uniform(min(lower, sqrt(r)), sqrt(r))):
                ub = sqrt(max(0.0, r - B * B))
                for u in (np.zeros(2), ub * g.uniform(0.0, 1.0) * np.array([np.cos(j), np.sin(j)])):
                    pair = np.array([[*u, B, 0], [*u, B - 1, 0]])
                    if constraint(t, pair, r):
                        out.append((t, np.vstack((t[:3], pair)), np.eye(4)[2:], B))
        else:
            for z in (0.0, 0.2, 0.56, 0.99):
                m = g.normal(size=4)
                m[2] = 0.0
                m *= z * h / np.linalg.norm(m)
                pair = np.array([m + 0.5 * np.eye(4)[2], m - 0.5 * np.eye(4)[2]])
                if constraint(t, pair, r):
                    out.append((t, np.vstack((t[:k], pair)), np.empty((0, 4)), 0.0))
    return out


def cloud(c: Case, r: float, n: int, seed: int) -> A:
    d = dirs(n, seed)
    t = radii(d, r, c[1])
    if c[3]:
        t = np.minimum(t, c[3] / np.maximum(np.linalg.norm(d @ c[2].T, axis=1), 1e-9))
    return t[:, None] * d


def proxy(c: Case, r: float) -> float:
    x = cloud(c, r, 256, 923)
    return float(np.mean(np.sum((x - x.mean(0)) ** 2, axis=1) ** 2))


def score(c: Case, r: float, n: int, seeds: list[int]) -> int:
    x = np.rint(SCALE * (1 - 2e-6) * cloud(c, r, n, 667)).astype(np.int64)
    return min(paint(x, s, 0.8)[n][0] for s in seeds)


def scan(n: int, i: int) -> None:
    r = RS[i]
    out = ROOT / f"h{n}-{i}.json"
    if out.exists():
        return
    g = np.random.default_rng(4110 + n + 6 * i)
    shapes = rows(n, r, g)
    stats = {}
    for f in NAMES[: 5 + (n == 5)]:
        start = monotonic()
        opts = []
        for tag, p in shapes.items():
            items = bodies(p, r, f, g)
            if not items:
                continue
            best = max(items, key=lambda q: proxy(q, r))
            opts.append((proxy(best, r), tag, best))
        opts.sort(key=lambda t: -t[0])
        selected = opts[:4] + [q for q in opts[4:] if q[1] in ("regular", "short1", "short2")]
        mids = [score(c, r, 1200, [141, 211]) for _, _, c in selected]
        indices = list(np.argsort(-np.array(mids))[:2])
        if 0 not in indices:
            indices.append(0)
        data = []
        for idx in indices:
            _, tag, c = selected[idx]
            t = score(c, r, 5000, [141, 211])
            data.append(
                [
                    t,
                    tag,
                    mids[idx],
                    [q.tolist() if isinstance(q, np.ndarray) else float(q) for q in c],
                ]
            )
        data.sort(key=lambda a: -a[0])
        print(
            n, i, f, len(opts), [row[:3] for row in data], round(monotonic() - start, 1), flush=True
        )
        stats[f] = data
    out.write_text(json.dumps(stats, separators=(",", ":")) + "\n")


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        for support in [4, 5]:
            scan(support, int(arg))
