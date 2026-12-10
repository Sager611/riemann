"""Frozen deletion feasibility and robust lower lists on the second eight-point core."""

# /// script
# dependencies = ["numpy", "scipy"]
# ///

from itertools import product
from sys import argv

import numpy as np
from chain_check import B, fixture, support
from irreducible_eight import EDGES, HUES, points
from numpy.typing import NDArray
from scipy.optimize import linprog, minimize

Vec = NDArray[np.float64]
M = np.array([0.5] * 8 + [1.0])
RAW, INIT, _, _ = fixture(mutate=False)
P = np.array([[float((s.lo + s.hi) / 2) for s in p] for p in (*RAW, *points(RAW))])
ROW = np.c_[-2 * P * M, np.ones(len(P))]
OFF = P**2 @ M
MASS = np.array([1.0] * 8 + [0.0] * 2)
H = float(1 - B)


def initial_sets(hue: int) -> set[int]:
    """A frozen point cannot be far to a same-hue strict guard or a fixed point."""
    hs = {i for i, v in enumerate(RAW[:28]) if hue in support(v)}
    hs.update(i for i, q in enumerate((*INIT, *HUES)) if i >= 28 and q == hue)
    return hs


def upper(hue: int, targets: tuple[int, ...]) -> tuple[float, Vec, Vec]:
    """LP over one independent moment variable; omits rank-one constraint."""
    rows = np.eye(8) - np.eye(8)[hue]
    bounds = np.ones(len(P))
    bounds[list(initial_sets(hue))] -= 1e-7
    ds = np.array(targets) + 60
    d = ROW[ds]
    a = np.vstack((np.c_[ROW, np.zeros(len(P))], np.c_[rows, np.zeros((8, 3))], np.c_[-d, np.ones(len(ds))]))
    b = np.hstack((bounds - OFF, np.zeros(8), OFF[ds]))
    r = linprog(np.array([0.0] * 10 + [-1.0]), A_ub=a, b_ub=b, A_eq=np.c_[MASS[None, :], [[0.0]]], b_eq=[1.0],
                bounds=[(-0.5, 1.0)] * 8 + [(-H, H), (0.0625, 0.625), (0.0, 1.0)], method="highs",
                options={"threads": 1, "parallel": False})
    return float(r.x[-1]), r.x[:9], r.ineqlin.marginals


def screen() -> None:
    """Print one feasible robust row if all its foreign slots have margin."""
    allowed = []
    caps = {}
    for i, old in enumerate(HUES):
        ring = {old, 8}
        for j in range(8):
            if j == old:
                continue
            cap, _, _ = upper(j, (i,))
            caps[i, j] = cap
            if cap < 0.999:
                ring.add(j)
        allowed.append(sorted(ring))
    print(f"Strongly safe lists: {allowed}")
    ans = next((c for c in product(*allowed) if all(c[i] != c[j] for i, j in EDGES)), None)
    print(f"Robust row (numerical until certified): {ans}")
    if ans is not None:
        for i, j in enumerate(ans):
            if j not in (HUES[i], 8):
                _, _, d = upper(j, (i,))
                print(i, j, caps[i, j], tuple((k, round(-1e5*float(v))) for k, v in enumerate(d) if v < -1e-5))


def fit(hue: int, targets: tuple[int, ...], other: Vec, initial: Vec) -> tuple[float, float, Vec]:
    """Strict genuine sphere contacts, testing every real distance including rank."""
    inds = [60 + i for i in targets]
    hs = initial_sets(hue)
    others = np.vstack((np.delete(P, inds, axis=0), other))
    f = np.delete(np.array([float(i in hs) for i in range(len(P))]), inds)
    gaps = np.hstack((f, np.zeros(len(other))))
    labels = np.array([j for j in range(8) if j != hue])

    def con(x: Vec) -> Vec:
        p = x[:9]
        return np.hstack((1 - x[-1] - gaps * 1e-6 - (p - others)**2 @ M, p[hue] - p[labels] - 1e-4))

    def eq(x: Vec) -> Vec:
        p = x[:9]
        return np.hstack((sum(p[:8]) - 1, (p - P[inds])**2 @ M - 1))

    r = minimize(lambda x: -float(x[-1]), np.append(initial, 0.0), method="SLSQP",
                 constraints=({"type": "eq", "fun": eq}, {"type": "ineq", "fun": con}),
                 bounds=[(-0.5, 1.0)] * 8 + [(-H, H), (-0.5, 0.5)], options={"ftol": 2e-11, "maxiter": 90})
    err = max(float(max(abs(eq(r.x)))), -float(min(con(r.x))))
    return float(r.x[-1]), err, r.x[:9]


def pairs() -> None:
    """Bounded multi-contact discriminator: can a blocker of one hue see two roles?"""
    for t in ((0, 1), (0, 4), (0, 2), (1, 3), (0, 5), (1, 5)):
        found = False
        for j in range(8):
            if j in {HUES[i] for i in t}:
                continue
            cap, seed, _ = upper(j, t)
            if cap < 0.999:
                continue
            slack, err, z = fit(j, t, np.zeros((0, 9)), seed)
            if slack > 1e-5 and err < 1e-8:
                print(t, j, f"slack {slack:.8f}", tuple(round(float(x) * 10**9) for x in z))
                found = True
                break
        if not found:
            print(t, "no fit in tested affine-admissible hues")


if __name__ == "__main__":
    if argv[1:] == ["--pairs"]:
        pairs()
    else:
        screen()
