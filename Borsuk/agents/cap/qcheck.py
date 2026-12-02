"""qcheck.py — independent brute-force check of Q(phi) (sampled directions; under-estimates slightly)."""
import sys

import numpy as np

from qphi import simplex4
from axis_patch import fib_sphere


def main() -> None:
    rng = np.random.default_rng(11)
    v = simplex4()
    nu = v[0][None, :] - v[1:]
    nu /= np.linalg.norm(nu, axis=1, keepdims=True)
    q = rng.standard_normal((60000, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    q = q[np.all(q @ nu.T > 0, axis=1)][:1500]
    w3 = fib_sphere(int(sys.argv[1]) if len(sys.argv) > 1 else 3000)
    for phi in (0.0, 30.0, 60.0):
        a, b = np.radians(60 - phi), np.radians(60 + phi)
        hit = np.zeros(q.shape[0], dtype=bool)
        for i in range(q.shape[0]):
            basis = np.linalg.svd(q[i][None, :])[2][1:]
            w = w3 @ basis
            s = np.cos(a) * q[i] + np.sin(a) * w
            t = np.cos(b) * q[i] - np.sin(b) * w
            ok = np.all(s @ nu.T >= 0, axis=1) & np.all(t @ nu.T >= 0, axis=1)
            hit[i] = ok.any()
        print(f"phi {phi:4.1f}: brute-force Q = {hit.mean():.4f} +- {np.sqrt(hit.mean()*(1-hit.mean())/len(hit)):.4f}")


if __name__ == "__main__":
    main()
