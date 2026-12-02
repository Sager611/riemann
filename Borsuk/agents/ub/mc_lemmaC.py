"""Falsification test of Lemma C (agent ub): maximise |u - d_sigma| and |m - m0| over unit chords of the closed
cell C_0 inside B(0, R), R^2 = 3/10 + delta, by SLSQP from many random starts; compare with the rigorous sup
(omega^, tau^) of m1_bound.py.  Also report the largest min_sigma |u - d_sigma| (any pattern).
Usage: uv run --no-project --with numpy --with scipy python mc_lemmaC.py DELTA [NSTARTS]
"""
from __future__ import annotations

import itertools
import sys

import numpy as np
from scipy.optimize import minimize

# regular simplex v_0..v_4 in R^4 (closed form, unit, <v_i, v_j> = -1/4)
E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
B = U5[:, :4]                      # orthonormal basis of the hyperplane sum = 0
V = (E5 @ B) / np.linalg.norm(E5 @ B, axis=1, keepdims=True)
assert np.allclose(V @ V.T, 1.25 * np.eye(5) - 0.25), "simplex Gram"
W = -V[1:]                          # generators w_a = -v_a of C_0
A = W.T                             # x = A s
LAM = 1 / np.sqrt(5)
M0 = (LAM / 2) * V[0]
SIGMAS = [np.array(s, float) for s in itertools.product((1, -1), repeat=4) if sum(s) == 0]
D = {tuple(s): LAM * A @ s for s in SIGMAS}


def run(delta: float, nstarts: int, seed: int = 1) -> None:
    R2 = 0.3 + delta
    rng = np.random.default_rng(seed)
    best_u, best_m, best_any = 0.0, 0.0, 0.0
    worst_pattern = None
    for k in range(nstarts):
        sig = SIGMAS[k % len(SIGMAS)]
        target = ("u", "m")[(k // len(SIGMAS)) % 2]
        lam = np.sqrt(0.2)
        s0 = np.where(sig > 0, lam, 0.0) + rng.normal(0, 0.05, 4)
        t0 = np.where(sig < 0, lam, 0.0) + rng.normal(0, 0.05, 4)
        z0 = np.clip(np.concatenate([s0, t0]), 0, None)
        d = D[tuple(sig)]

        def obj(z: np.ndarray) -> float:
            s, t = z[:4], z[4:]
            if target == "u":
                return -float(np.sum((A @ (s - t) - d) ** 2))
            return -float(np.sum((A @ (s + t) / 2 - M0) ** 2))

        cons = [
            {"type": "ineq", "fun": lambda z: R2 - float(np.sum((A @ z[:4]) ** 2))},
            {"type": "ineq", "fun": lambda z: R2 - float(np.sum((A @ z[4:]) ** 2))},
            {"type": "eq", "fun": lambda z: float(np.sum((A @ (z[:4] - z[4:])) ** 2)) - 1.0},
        ]
        res = minimize(obj, z0, method="SLSQP", bounds=[(0, None)] * 8, constraints=cons,
                       options={"maxiter": 500, "ftol": 1e-14})
        z = res.x
        s, t = z[:4], z[4:]
        x, y = A @ s, A @ t
        ok = (np.dot(x, x) <= R2 + 1e-9 and np.dot(y, y) <= R2 + 1e-9 and abs(np.linalg.norm(x - y) - 1) < 1e-7
              and z.min() >= -1e-12)
        if not ok:
            continue
        u, m = x - y, (x + y) / 2
        dmin = min(min(np.linalg.norm(u - D[tuple(sg)]), np.linalg.norm(u + D[tuple(sg)])) for sg in SIGMAS)
        best_any = max(best_any, dmin)
        pat = np.where(s >= t, 1.0, -1.0)
        if pat.sum() != 0:
            worst_pattern = (s, t)
            continue
        du = np.linalg.norm(u - D[tuple(pat)])
        dm = np.linalg.norm(m - M0)
        best_u, best_m = max(best_u, du), max(best_m, dm)
    print(f"delta={delta}: max|u-d_sigma(pattern)|={best_u:.6f}  max|m-m0|={best_m:.6f}  "
          f"max min_sigma|u-+d_sigma|={best_any:.6f}  sqrt(5delta)={np.sqrt(5*delta):.6f}  "
          f"wrong-pattern chord found: {worst_pattern is not None}")


if __name__ == "__main__":
    delta = float(sys.argv[1])
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 600
    run(delta, n)
