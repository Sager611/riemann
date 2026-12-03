"""Sigma-sphere |c| scan and star exponent with more samples (agent chords4). NUMERICAL. Uses struct_exp.py.
Usage: uv run --no-project --with numpy python struct_scan.py N
"""
from __future__ import annotations

import itertools
import sys

import numpy as np

from struct_exp import S0, V, W, cap_sample, sigma_good, star_good


def main() -> None:
    n = int(sys.argv[1])
    rng = np.random.default_rng(17)
    print("Sigma-sphere, E1/delta^2 for |c|^2 = 1/20 + kappa*delta")
    for delta in (0.002, 0.008):
        R2 = 0.3 + delta
        row = []
        for kappa in (0.1, 0.25, 0.4, 0.55, 0.7, 0.85):
            c2 = 0.05 + kappa * delta
            band = R2 - 0.25 - c2
            th = 4.0 * np.sqrt(delta) / S0
            pts, frac = cap_sample(V[0], min(th, 1.2), n, rng)
            Es = 5 * frac * sigma_good(np.sqrt(c2) * pts, band).mean()
            row.append(f"k={kappa}: {Es / delta ** 2:7.1f}")
        print(f"delta={delta}: " + "  ".join(row))
        sys.stdout.flush()
    print("star (hub on the circumsphere): E1, E1/delta^2, E1/delta^2.5")
    for delta in (0.0005, 0.001, 0.002, 0.004, 0.008, 0.016, 0.032):
        R2 = 0.3 + delta
        Est = 0.0
        th2 = min(6.0 * np.sqrt(delta), 1.0)
        for a, b in itertools.combinations(range(4), 2):
            e = W[a] + W[b]
            e /= np.linalg.norm(e)
            pts2, frac2 = cap_sample(e, th2, n, rng)
            Est += frac2 * star_good(np.sqrt(R2) * pts2, R2).mean()
        Est *= 5
        print(f"delta={delta:.4f}  E1={Est:.4e}  /d^2={Est / delta ** 2:8.2f}  /d^2.5={Est / delta ** 2.5:8.2f}")
        sys.stdout.flush()


if __name__ == "__main__":
    main()
