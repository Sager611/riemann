"""Numerical discriminator for putting actual frozen deletions on the four-borrower chain."""

from itertools import combinations

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from pilot import LABELS, W, distances, layer, old

Array = NDArray[np.float64]
P = (0, 2, 1, 3, 6, 7, 4, 5, 8)
A = np.array([1.0] * 8 + [-1.0])
BASE = old()
TARGET = np.vstack([layer(1, (0, 1), (4, 5))] * 2)
NEUTRAL_GAP = 0.001


def reflect(rows: Array) -> Array:
    """Swap low labels 1/2, exchange neutral blocks, reflect height."""
    return rows[..., P] * A


def pair_slacks(points: Array) -> Array:
    """Squared-distance upper slacks."""
    return np.array([1 - float(distances(x - y)) for x, y in combinations(points, 2)])


def borrowers() -> Array:
    """Fit the symmetric contact system with strict label margins."""
    ref = np.array([
        [0.34518356, -0.0863196, 0.32801454, 0.02671751, -0.15194189, -0.15194189, 0.34514388, 0.34514388, -0.28902366],
        [0.04120492, 0.30669558, 0.20484484, 0.15576337, -0.16094994, -0.16094994, 0.30669558, 0.30669558, -0.37156486],
    ])
    margin = np.ones((2, len(BASE))) * 0.0005
    mask = np.arange(len(BASE)) != 9

    def equal(flat: Array) -> Array:
        y = flat.reshape(2, 9)
        z = reflect(y)
        return np.hstack((
            y[:, :8].sum(axis=1) - 1,
            y[:, (4, 6)].ravel() - y[:, (5, 7)].ravel(),
            distances(y - TARGET) - 1,
            distances(y - z) - 1,
            distances(y[0] - z[1]) - 1,
        ))

    def slacks(flat: Array) -> Array:
        y = flat.reshape(2, 9)
        labels = [y[i, j] - y[i, k] - NEUTRAL_GAP for i, j in enumerate((0, 1)) for k in range(8) if k != j]
        d = 1 - distances(y[:, None, :] - BASE[None, :, :])
        return np.hstack(((d - margin)[:, mask].ravel(), labels, 1 - distances(y[0] - y[1])))

    res = minimize(lambda x: float(np.sum((x - ref.flatten()) ** 2)), ref.flatten(), method="SLSQP",
                   constraints=({"type": "eq", "fun": equal}, {"type": "ineq", "fun": slacks}),
                   options={"maxiter": 120, "ftol": 1e-12})
    if np.max(np.abs(equal(res.x))) > 1e-8 or np.min(slacks(res.x)) < -1e-8:
        raise ValueError((res.message, np.max(np.abs(equal(res.x))), np.min(slacks(res.x))))
    y = res.x.reshape(2, 9)
    first_block = block(np.vstack((y, reflect(y))), 0, 3, [], None)[1]

    def full_equal(flat: Array) -> Array:
        z = flat[-9:]
        return np.hstack((equal(flat[:-9]), z[:8].sum() - 1, distances(flat[:9] - z) - 1))

    def full_slack(flat: Array) -> Array:
        z = flat[-9:]
        ps = flat[:-9].reshape(2, 9)
        rest = np.vstack((BASE, ps[1], reflect(ps), reflect(z)))
        return np.hstack((slacks(flat[:-9]), 0.997 - distances(rest - z),
                          [z[3] - z[k] - NEUTRAL_GAP for k in range(8) if k != 3]))

    ref_full = np.hstack((res.x, first_block))
    joint = minimize(lambda x: float(np.sum((x - ref_full) ** 2)), ref_full, method="SLSQP",
                     constraints=({"type": "eq", "fun": full_equal}, {"type": "ineq", "fun": full_slack}),
                     options={"maxiter": 140, "ftol": 1e-12})
    if np.max(np.abs(full_equal(joint.x))) > 1e-6 or np.min(full_slack(joint.x)) < -1e-6:
        raise ValueError((joint.message, np.max(np.abs(full_equal(joint.x))), np.min(full_slack(joint.x))))
    y = joint.x[:-9].reshape(2, 9)
    print("Symmetric witness candidates:")
    for row in y:
        print(tuple(round(float(p), 10) for p in row))
    return np.vstack((y, reflect(y)))


def block(points: Array, i: int, j: int, previous: list[Array], lock: int | None) -> tuple[float, Array]:
    """Fit a j-coloured unit neighbour of point i, optionally pinned to anchor lock."""
    rest = np.vstack((BASE, np.delete(points, i, axis=0), *previous))
    if lock is not None:
        rest = np.delete(rest, lock, axis=0)
    target = points[i]
    start = BASE[j] * 0.6 + 0.4 * np.array([0.125] * 8 + [0.0])
    start[8] = -target[8] * 0.7

    def equal(x: Array) -> Array:
        y = x[:-1]
        constraints = [y[:8].sum() - 1, distances(y - target) - 1]
        if lock is not None:
            constraints.append(distances(y - BASE[lock]) - 1)
        return np.array(constraints)

    def slacks(x: Array) -> Array:
        y = x[:-1]
        return np.hstack((1 - distances(y - rest) - x[-1], [y[j] - y[k] - NEUTRAL_GAP for k in range(8) if k != j]))

    best = (-1.0, start)
    for t in (0.0, 0.05, -0.1):
        a = start.copy()
        a[8] += t
        res = minimize(lambda x: -x[-1], np.append(a, 0.001), method="SLSQP",
                       constraints=({"type": "ineq", "fun": slacks}, {"type": "eq", "fun": equal}),
                       options={"maxiter": 100, "ftol": 1e-9})
        if (res.x[-1] > best[0] and np.max(np.abs(equal(res.x))) < 1e-7 and np.min(slacks(res.x)) > -1e-7):
            best = (float(res.x[-1]), res.x[:-1])
    return best


def main() -> None:
    """Report maximum insertion slack for each foreign colour, individually and jointly."""
    points = borrowers()
    previous: list[Array] = []
    for i in range(2):
        for j in range(8):
            if j == LABELS[i]:
                continue
            margin, _ = block(points, i, j, [], None)
            margin2, x = block(points, i, j, previous + [reflect(z) for z in previous], None)
            if margin2 > 0.00001 and np.max(distances(reflect(x) - x)) < 0.99999 and (
                not previous or distances(reflect(x) - np.array(previous)).max() < 0.99999
            ):
                previous.extend((x, reflect(x)))
                print(i, j, f"{margin:.5f} {margin2:.5f}", tuple(round(float(p), 9) for p in x))
            else:
                print(i, j, f"{margin:.5f} {margin2:.5f}", "no joint fit")


if __name__ == "__main__":
    main()
