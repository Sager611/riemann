"""High-radius tetrahedra, squared-edge coordinates. Only the rational endpoints are proofs."""

from fractions import Fraction as Q

import numpy as np
from scipy.stats.qmc import Sobol


def run(s: Q) -> None:
    a = 16 * (Q(3, 8) - s)
    b = a / (1 - a / 2)
    assert b < 1
    lower = (a**6 + 6 * a**5 * a * a / (1 + a) / 14) / 720
    upper = (
        min(b**6, a**6 + sum((b**j * a ** (5 - j) for j in range(6)), Q()) * b * b / (1 - b) / 14)
        / 720
    )
    print(s, "min edge²", 1 - b, "bounds", float(lower), float(upper), flush=True)
    stats = []
    P = np.eye(4) - 0.25
    for seed in range(8):
        u = Sobol(5, scramble=True, seed=seed + 521).random_base2(15)
        x = np.diff(np.sort(u), axis=1, prepend=0.0, append=1.0)
        delta = np.zeros((len(x), 4, 4))
        i, j = np.triu_indices(4, 1)
        delta[:, i, j] = x
        delta += delta.transpose(0, 2, 1).copy()
        eig, U = np.linalg.eigh(P @ delta @ P)
        z = (U.transpose(0, 2, 1) @ (P @ delta)).sum(2) ** 2 / 2
        lo = np.full(len(x), float(a))
        h = np.full(len(x), float(b))
        for _ in range(36):
            t = (lo + h) / 2
            val = t - t * t * (z / (1 + t[:, None] * eig)).sum(1)
            mask = val < float(a)
            lo[mask] = t[mask]
            h[~mask] = t[~mask]
        stats.append(float(np.mean(t**6) / 720))
    print("volume", np.mean(stats), "se", np.std(stats, ddof=1) / np.sqrt(len(stats)), flush=True)


if __name__ == "__main__":
    for threshold in [".3625", ".360", ".357"]:
        run(Q(threshold))
