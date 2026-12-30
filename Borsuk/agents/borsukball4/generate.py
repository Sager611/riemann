"""Ordinary radial samples plus enclosing-sphere/contact strata and their mirrors."""

from itertools import combinations

import numpy as np
from scipy.stats.qmc import Sobol

from family import KINDS, RS, F, IntArray, M, check, sites


def stencil(
    raw: str, kind: str, num: int = 8500, count: int = 256
) -> tuple[list[list[int]], IntArray]:
    p = sites(raw, kind)
    r = float(raw)
    xs = [p]
    for k in (3, 2, 1):
        for ids in combinations(range(4), k):
            L = p[list(ids)]
            centre = np.linalg.pinv(L) @ np.full(k, r - 0.5)
            if centre @ centre > r + 1e-12:
                continue
            R = np.sqrt(max(0.0, r - centre @ centre))
            Z = np.linalg.svd(L)[-1][k:]
            if k == 3:
                u = np.ones((1, 1))
            elif k == 2:
                theta = np.arange(count) * np.pi * 2 / count
                u = np.c_[np.sin(theta), np.cos(theta)]
            else:
                z = Sobol(2, seed=399).random_base2(11)
                theta = z[:, 0] * np.pi * 2
                t = z[:, 1] * 2 - 1
                u = np.c_[np.sqrt(1 - t * t) * np.sin(theta), np.sqrt(1 - t * t) * np.cos(theta), t]
            y = centre + R * u @ Z
            valid = (y @ p.T).min(1) >= r - 0.5 - 1e-10
            xs.append(y[valid])
    size = (num - 1).bit_length()
    z = Sobol(3, seed=41).random_base2(size)
    t = z[:, 0]
    a, b = z[:, 1] * np.pi * 2, z[:, 2] * np.pi
    u = np.c_[
        np.sqrt(t) * np.cos(a),
        np.sqrt(t) * np.sin(a),
        np.sqrt(1 - t) * np.sin(b),
        np.sqrt(1 - t) * np.cos(b),
    ]
    c = (u @ p.T).min(1)
    y = u * np.minimum(np.sqrt(r), c + np.sqrt(1 - r + c * c))[:, None]
    basis = np.rint(F * p[:, :3]).astype(np.int64).tolist()
    front = np.rint((M - 20) * np.vstack(xs)).astype(np.int64)
    front[:, 3] = abs(front[:, 3])
    front = np.unique(front, axis=0)
    np.random.default_rng(42).shuffle(front)
    # First 1,536: at most 1,216 representatives on contact/ball intersections.
    cloud = np.rint(y * (M - 20)).astype(np.int64)
    cnt = min(608, len(front))
    x = np.vstack((front[:cnt], cloud[: 768 - cnt], front[cnt : cnt + 2200], cloud[768 - cnt :]))[
        : num // 2
    ]
    allpoints = np.repeat(x, 2, axis=0)
    allpoints[1::2, 3] *= -1
    allpoints[:, 3] = np.minimum(allpoints[:, 3], M // 2)
    check(raw, kind, basis, allpoints)
    return basis, allpoints


if __name__ == "__main__":
    for raw in RS:
        for kind in KINDS:
            b, p = stencil(raw, kind)
            print(raw, kind, len(p))
