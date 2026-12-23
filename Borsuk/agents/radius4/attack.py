"""Numerical attack on the large-radius five-part rule for five contacts in R^4.

Independent of the certificate's own code: contacts are random, the polar frame comes from
an SVD, and pairs of lens points with a common label are pushed apart by projected ascent.
A same-label pair at distance >= 1 would refute the claim. This is evidence, not proof.
Usage: attack.py certificates/large.json [systems] [seed] [r_max] [threshold shift]
"""
from __future__ import annotations

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from numpy.typing import NDArray

Arr = NDArray[np.float64]
R_LO, R_HI, ANCHOR = 0.36635, 0.3884, 0.3641


def contacts(rng: np.random.Generator) -> tuple[Arr, float, float, Arr] | None:
    """Five points of diameter 1 around their circumcentre: (points, r, mu, weights)."""
    base = np.eye(5) - 0.2
    basis = np.linalg.svd(base)[2][:4]
    p = base @ basis.T
    p = p + rng.normal(scale=rng.uniform(0.02, 0.22), size=(5, 4))
    lhs = 2 * (p[1:] - p[0])
    rhs = (p[1:] ** 2).sum(1) - (p[0] ** 2).sum()
    p = p - np.linalg.solve(lhs, rhs)
    dist = np.linalg.norm(p[:, None] - p[None], axis=2)
    p = p / dist.max()
    lam = np.linalg.solve(np.vstack([p.T, np.ones(5)]), np.array([0, 0, 0, 0, 1.0]))
    if lam.min() <= 1e-3:
        return None
    order = np.argsort(-lam)
    return p[order], float((p[0] ** 2).sum()), float(lam.min()), lam[order]


def frame(p: Arr, mu: float) -> tuple[Arr, float]:
    """Orthogonal map to (1-perp in R^4) + height, with BP = (I+M)^(1/2) P / sqrt 2."""
    up = p[4] - p[4] @ np.linalg.pinv(p[:4] - p[0]) @ (p[:4] - p[0])
    up = up / np.linalg.norm(up)
    h = -float(p[0] @ up)
    u, _, vt = np.linalg.svd((p[:4] - p[:4].mean(0)).T, full_matrices=False)
    rot = vt[:3].T @ u[:, :3].T  # R^4 -> 1-perp; centred contacts become a symmetric PSD matrix
    return np.vstack([rot, up]), h


def labels(y: Arr, theta: Arr) -> NDArray[np.int64]:
    x = -np.sort(-y[:, :4], axis=1)
    z = x[:, :3] - x[:, 1:]
    return np.where(y[:, 4] >= z @ theta[:3] + theta[3], 4, np.argmax(y[:, :4], axis=1))


def project(x: Arr, centres: Arr, radii: Arr) -> Arr:
    for _ in range(60):
        for c, rad in zip(centres, radii):
            d = x - c
            n = np.linalg.norm(d, axis=1, keepdims=True)
            x = np.where(n > rad, c + d * (rad / np.maximum(n, 1e-300)), x)
    return x


def main() -> None:
    rows = [([float(Fraction(v)) for v in row[:4]], np.array([float(t) for t in row[4].split()]))
            for row in json.loads(Path(sys.argv[1]).read_text())]
    systems = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 0)
    r_max = float(sys.argv[4]) if len(sys.argv) > 4 else R_HI
    shift = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
    done, worst, tries = 0, 0.0, 0
    while done < systems:
        tries += 1
        got = contacts(rng)
        if got is None:
            continue
        p, r, mu, _ = got
        if not R_LO <= r <= r_max:
            continue
        q, h = frame(p, mu)
        if r - h * h >= ANCHOR:
            continue
        match = [t for (l, u, a, b), t in rows if l <= r <= u and a <= h <= b]
        assert match, ("uncovered", r, h)
        theta = match[0] + np.array([0, 0, 0, shift])
        centres = np.vstack([np.zeros(4), p])
        radii = np.array([np.sqrt(r), 1, 1, 1, 1, 1])
        x = project(rng.normal(size=(1500, 4)) * 0.5, centres, radii)
        w = project(rng.normal(size=(1500, 4)) * 0.5, centres, radii)
        step = 0.2
        for _ in range(70):
            d = x - w
            d = d / np.maximum(np.linalg.norm(d, axis=1, keepdims=True), 1e-9)
            nx = project(x + step * d + rng.normal(scale=step / 3, size=x.shape), centres, radii)
            nw = project(w - step * d + rng.normal(scale=step / 3, size=x.shape), centres, radii)
            old = np.where(labels(x @ q.T, theta) == labels(w @ q.T, theta), np.linalg.norm(x - w, axis=1), -1.0)
            new = np.where(labels(nx @ q.T, theta) == labels(nw @ q.T, theta), np.linalg.norm(nx - nw, axis=1), -1.0)
            keep = (new > old)[:, None]
            x, w = np.where(keep, nx, x), np.where(keep, nw, w)
            step *= 0.93
        same = labels(x @ q.T, theta) == labels(w @ q.T, theta)
        top = float(np.linalg.norm(x - w, axis=1)[same].max())
        worst = max(worst, top)
        done += 1
    print(f"systems {done} (from {tries} draws), largest same-label distance {worst:.6f}")


main()
