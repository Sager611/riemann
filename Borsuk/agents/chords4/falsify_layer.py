"""Falsification tests for LAYER.md (agent chords4). NUMERICAL, not part of the proof.

Test 1 (Lemma D, cell geometry): SLSQP maximisation, over unit chords (x, y) of C_0 ∩ B(0,R) near the rigid chord of pairing
sigma, of  e(x,y) = |<m,d_sigma>| + |u - d_sigma|^2/4  (bound eps),  r(x,y) = |m - m0| + |u - d_sigma|/2  (bound rho1), and
minimisation of  l(x,y) = |m| - |u - d_sigma|/2  (bound mlow).  The certified constants come from layer_bound.py.
Test 2 (Theorem L on the Sigma-sphere X = B(c,1/2) ∩ B(0,R), completion K = B(c,1/2), phi(u) = <c,u>, m_K = c):
Haar rotations; every captured (cell, chord) must satisfy |phi(d*)| <= eps and |m* - c| <= rho1 for the pairing of the
captured chord; also reports E_1.
Usage: uv run --no-project --with numpy --with scipy python falsify_layer.py DELTA EPS RHO1 MLOW NROT
"""
from __future__ import annotations

import itertools
import sys

import numpy as np
from scipy.optimize import minimize

E5 = np.eye(5) - np.full((5, 5), 0.2)
U5, _, _ = np.linalg.svd(E5)
V = (E5 @ U5[:, :4])
V = V / np.linalg.norm(V, axis=1, keepdims=True)          # 5 unit vectors, <v_i, v_j> = -1/4
LAM = 1 / np.sqrt(5)
S0 = np.sqrt(1 / 20)
PAIRINGS = [np.array(s, float) for s in itertools.product([1, -1], repeat=4) if sum(s) == 0]   # 6 signed pairings


def cell_frame(k: int) -> tuple[np.ndarray, np.ndarray, list[np.ndarray], np.ndarray]:
    others = [j for j in range(5) if j != k]
    A = np.stack([-V[j] for j in others], axis=1)          # columns w_a = -v_a
    normals = np.stack([V[k] - V[j] for j in others])      # inward facet normals of C_k
    ds = [LAM * A @ s for s in PAIRINGS]
    return A, normals, ds, S0 * V[k]


def test1(delta: float, nstart: int = 40) -> None:
    R2 = 0.3 + delta
    A, Nn, ds, m0 = cell_frame(0)
    rng = np.random.default_rng(5)
    best = {"e": 0.0, "r": 0.0, "l": 9.0}
    for sidx, d in enumerate(ds):
        if sidx % 2:
            continue
        x0 = m0 + d / 2
        y0 = m0 - d / 2
        cons = [{"type": "ineq", "fun": lambda z, j=j: Nn[j] @ z[:4]} for j in range(4)]
        cons += [{"type": "ineq", "fun": lambda z, j=j: Nn[j] @ z[4:]} for j in range(4)]
        cons += [{"type": "ineq", "fun": lambda z: R2 - z[:4] @ z[:4]}, {"type": "ineq", "fun": lambda z: R2 - z[4:] @ z[4:]},
                 {"type": "eq", "fun": lambda z: (z[:4] - z[4:]) @ (z[:4] - z[4:]) - 1.0}]

        def parts(z: np.ndarray, d: np.ndarray = d) -> tuple[float, float, float]:
            x, y = z[:4], z[4:]
            m, u = (x + y) / 2, x - y
            e = abs(m @ d) + (u - d) @ (u - d) / 4
            r = np.linalg.norm(m - m0) + np.linalg.norm(u - d) / 2
            l = np.linalg.norm(m) - np.linalg.norm(u - d) / 2
            return e, r, l

        for key, sgn in (("e", -1.0), ("r", -1.0), ("l", 1.0)):
            idx = {"e": 0, "r": 1, "l": 2}[key]
            for _ in range(nstart):
                z0 = np.concatenate([x0, y0]) + rng.normal(scale=0.05, size=8)
                res = minimize(lambda z: sgn * parts(z)[idx], z0, constraints=cons, method="SLSQP",
                               options={"maxiter": 400, "ftol": 1e-13})
                z = res.x
                x, y = z[:4], z[4:]
                feas = (min(Nn @ x) >= -1e-10 and min(Nn @ y) >= -1e-10 and x @ x <= R2 + 1e-10 and y @ y <= R2 + 1e-10
                        and abs((x - y) @ (x - y) - 1) <= 1e-9)
                if not feas or np.linalg.norm((x - y) - d) > 0.5:
                    continue
                v = parts(z)[idx]
                best[key] = max(best[key], v) if key != "l" else min(best[key], v)
    print(f"[test1] delta={delta}: SLSQP max e = {best['e']:.6g} (= {best['e'] / delta:.4g} delta), "
          f"max r = {best['r']:.6g}, min l = {best['l']:.6g}")
    sys.stdout.flush()


def vertices_maxnorm(a: np.ndarray, b: np.ndarray) -> tuple[float, np.ndarray]:
    """max |v| over {v in R^4 : |<v, a_i>| <= b_i, i = 1..5} (vertex enumeration)."""
    best = -1.0
    arg = np.zeros(4)
    for drop in range(5):
        idx = [i for i in range(5) if i != drop]
        M = a[idx]
        if abs(np.linalg.det(M)) < 1e-12:
            continue
        Minv = np.linalg.inv(M)
        for signs in itertools.product([1.0, -1.0], repeat=4):
            v = Minv @ (np.array(signs) * b[idx])
            if abs(a[drop] @ v) <= b[drop] + 1e-12:
                n = float(np.linalg.norm(v))
                if n > best:
                    best, arg = n, v
    return best, arg


def test2(delta: float, eps: float, rho1: float, nrot: int, c2: float) -> None:
    R2 = 0.3 + delta
    rng = np.random.default_rng(11)
    c = np.zeros(4)
    c[0] = np.sqrt(c2)
    band = R2 - 0.25 - c2
    frames = [cell_frame(k) for k in range(5)]
    ncap = viol_phi = viol_rho = 0
    worst_phi = worst_rho = 0.0
    for _ in range(nrot):
        z = rng.normal(size=(4, 4))
        q, r = np.linalg.qr(z)
        Q = q * np.sign(np.diag(r))
        cp = Q.T @ c
        for k in range(5):
            A, Nn, ds, m0 = frames[k]
            bvec = 2 * (Nn @ cp)
            if bvec.min() < 0:
                continue
            a = np.vstack([Nn, cp])
            b = np.concatenate([bvec, [band]])
            mx, v = vertices_maxnorm(a, b)
            if mx < 1.0:
                continue
            ncap += 1
            vh = v / mx
            j = int(np.argmin([min(np.linalg.norm(vh - d), np.linalg.norm(vh + d)) for d in ds]))
            d = ds[j]
            phi_d = float(cp @ d)
            rho = float(np.linalg.norm(m0 - cp))
            worst_phi = max(worst_phi, abs(phi_d))
            worst_rho = max(worst_rho, rho)
            viol_phi += abs(phi_d) > eps
            viol_rho += rho > rho1
    print(f"[test2] delta={delta} |c|^2={c2:.5f}: {nrot} rotations, E1 ≈ {ncap / nrot:.5f} (= {ncap / nrot / delta ** 2:.1f} delta^2); "
          f"max|phi(d*)| = {worst_phi:.5g} (eps {eps:.5g}, violations {viol_phi}); max|m*-c| = {worst_rho:.5g} "
          f"(rho1 {rho1:.5g}, violations {viol_rho})")
    sys.stdout.flush()


def main() -> None:
    delta, eps, rho1, mlow, nrot = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
    test1(delta)
    print(f"         certified: eps = {eps:.6g}, rho1 = {rho1:.6g}, mlow = {mlow:.6g}")
    for c2 in (0.05, 0.05 + delta / 4, 0.05 + delta / 2):
        test2(delta, eps, rho1, nrot, c2)


if __name__ == "__main__":
    main()
