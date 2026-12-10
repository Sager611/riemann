"""Numerical pilot: two opposed retained-layer loans joined by K2,2."""

from itertools import combinations
from math import sqrt

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

Vector = NDArray[np.float64]
C = 12 / 37
B = 35 / 74
H = sqrt(3 * (1 - C**2) / 4 - C / 2) - B
W = np.array([0.5] * 8 + [1.0])
LABELS = (0, 1, 0, 2)
PAIRS = tuple(combinations(range(4), 2))


def layer(wing: int, low: tuple[int, ...], neutral: tuple[int, ...]) -> Vector:
    """Layer coordinates in the old hull."""
    return np.array([0.375 if j in low + neutral else -0.125 for j in range(8)] + [wing * H])


def old() -> Vector:
    """All retained sites."""
    out = list(np.hstack((np.eye(8), np.zeros((8, 1)))))
    for wing, groups in ((1, ((0, 1), (2, 3))), (-1, ((0, 2), (1, 3)))):
        for low in groups:
            out.append(np.array([0.125 + C * (0.25 - (j in low)) for j in range(8)] + [-wing * B]))
            out.extend(layer(wing, low, neutral) for neutral in ((4, 5), (6, 7), (4, 6), (5, 7)))
    return np.vstack(out)


def distances(delta: Vector) -> Vector:
    """Square in the normalized metric."""
    return np.sum(delta**2 * W, axis=-1)


def main() -> None:
    """Run six bounded-start fits; do not treat solver failures as exclusions."""
    base = old()
    # Ordering: positive layer borrowed by the two negative rows and vice versa.
    for neutral in ((4, 5), (4, 6), (6, 7)):
        targets = np.array([layer(1, (0, 1), (4, 5))] * 2 + [layer(-1, (0, 2), neutral)] * 2)
        init = np.array([
            [0.125 + 0.34 * ((z[j] < 0 or j == k) - 5 / 8) for j in range(8)]
            + [-np.sign(z[8]) * 0.38]
            for z, k in zip(targets, LABELS, strict=True)
        ])

        def slacks(flat: Vector, targets: Vector = targets) -> Vector:
            x = flat[:-1].reshape(4, 9)
            pair_dist = np.array([float(distances(x[i] - x[j])) for i, j in PAIRS])
            cross = np.array([float(distances(x[i] - x[j])) for i in range(2) for j in range(2, 4)])
            maxdiffs = np.array([x[i, k] - x[i, j] for i, k in enumerate(LABELS) for j in range(8) if k != j])
            return np.concatenate((
                (1 - distances(x[:, None, :] - base[None, :, :])).ravel(),
                1 - pair_dist,
                distances(x - targets) - flat[-1],
                cross - flat[-1],
                maxdiffs,
                x[:, 8] * np.array([-1, -1, 1, 1]),
            ))

        for perturb in (0.0, 0.02):
            x = init.flatten() + perturb * np.sin(np.arange(36))
            result = minimize(
                lambda row: -row[-1], np.append(x, 0.7), method="SLSQP",
                constraints=(
                    {"type": "ineq", "fun": slacks},
                    {"type": "eq", "fun": lambda a: a[:-1].reshape(4, 9)[:, :8].sum(axis=1) - 1},
                ),
                options={"maxiter": 180, "ftol": 1e-10},
            )
            p = result.x
            print(neutral, f"U~{p[-1]:.8f}", f"min slack {slacks(p).min():.2g}", result.message)
            if p[-1] > 0.9999999:
                z = p[:-1].reshape(4, 9)
                for i, row in enumerate(z):
                    contact = np.flatnonzero(distances(row - base) > 0.99999999)
                    print("row", i, np.round(row, 10), "old contacts", contact)


if __name__ == "__main__":
    main()
