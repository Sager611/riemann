"""Reversal-closed Lemma-M family (agent cap2): Hopf field restricted to a cap D = {u : angle(u, 1) <= rho},
rho = arccot(2c), c = sqrt(r - 1/4).  For u, v in D: |m(u) - m(v)| = c|u - v| <= (1/2) min(|u - v|, |u + v|) because the angle
between u and v is <= 2 rho (cot(theta/2) >= 2c).  So every pair of its UNORDERED chords satisfies Lemma M in every orientation.
Capture of cell k: the polyhedral cone K = {u : M_x u, M_y u in cell k} meets D, i.e. angle(1, K) <= rho (K full-dimensional
for a.e. rotation).  angle(1, K): maximise <u, 1> over K, |u| <= 1 (SLSQP; convex).
Usage: uv run --no-project --with numpy --with scipy python hopfcap_E.py NROT SEED r1 r2 ...
"""
from __future__ import annotations

import sys

import numpy as np
from scipy.optimize import linprog, minimize

V = np.zeros((5, 4))
V[0, 0] = 1.0
EPS = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
for k in range(4):
    V[k + 1] = [-0.25, *(np.sqrt(5) / 4 * np.array(EPS[k]))]
IL = np.array([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]], dtype=float)
U0 = np.array([1.0, 0, 0, 0])


def haar(rng: np.random.Generator) -> np.ndarray:
    z = rng.normal(size=(4, 4))
    q, r = np.linalg.qr(z)
    return q * np.sign(np.diag(r))


def cone_rows(W: np.ndarray, k: int, Mx: np.ndarray, My: np.ndarray) -> np.ndarray:
    rows = []
    for j in range(5):
        if j == k:
            continue
        d = W[k] - W[j]
        d = d / np.linalg.norm(d)
        rows.append(d @ Mx)
        rows.append(d @ My)
    return np.array(rows)


def best_cos(A: np.ndarray) -> float:
    """max <u, U0> over {A u >= 0, |u| <= 1}; returns -2 if the cone is {0} (LP test)."""
    res = linprog(np.array([0, 0, 0, 0, -1.0]), A_ub=np.hstack([-A, np.ones((8, 1))]), b_ub=np.zeros(8),
                  bounds=[(-1, 1)] * 4 + [(None, 1)], method="highs")
    if res.status != 0 or -res.fun <= 1e-9:
        return -2.0
    u_start = res.x[:4] / np.linalg.norm(res.x[:4])
    cons = [{"type": "ineq", "fun": lambda u: A @ u, "jac": lambda u: A},
            {"type": "ineq", "fun": lambda u: 1 - u @ u, "jac": lambda u: -2 * u}]
    best = float(u_start @ U0)
    for st in (u_start, U0 * 0.5 + 0.5 * u_start):
        out = minimize(lambda u: -u @ U0, st, jac=lambda u: -U0, constraints=cons, method="SLSQP",
                       options={"ftol": 1e-12, "maxiter": 200})
        u = out.x
        if np.all(A @ u >= -1e-9) and u @ u <= 1 + 1e-9:
            best = max(best, float(u @ U0) / max(np.linalg.norm(u), 1e-12))
    return best


def main() -> None:
    nrot, seed = int(sys.argv[1]), int(sys.argv[2])
    for rs in sys.argv[3:]:
        r = float(rs)
        c = np.sqrt(r - 0.25)
        rho = np.arctan(1 / (2 * c))
        Mx = c * IL + 0.5 * np.eye(4)
        My = c * IL - 0.5 * np.eye(4)
        rng = np.random.default_rng(seed)
        tot = 0
        anyb = 0
        for _ in range(nrot):
            W = V @ haar(rng).T
            nb = 0
            for k in range(5):
                bc = best_cos(cone_rows(W, k, Mx, My))
                if bc >= np.cos(rho) - 1e-12:
                    nb += 1
            tot += nb
            anyb += nb > 0
        print(f"r = {r:.5f} c = {c:.5f} cap radius rho = {np.degrees(rho):.3f} deg: E_1 = {tot / nrot:.4f}  "
              f"P(some bad) = {anyb / nrot:.4f}  ({nrot} rotations)", flush=True)


if __name__ == "__main__":
    main()
