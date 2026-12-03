"""Numerical exploration (agent capture2): unbalanced (vertex-facet) unit chords of C0 ∩ B(0,R).
NUMERICAL only (SLSQP, random starts). Usage: python vf_numeric.py delta1 delta2 ...  (delta = r - 3/10)"""
from __future__ import annotations
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import sqrtm

G = (5 * np.eye(4) - np.ones((4, 4))) / 4
A = np.real(sqrtm(G))                       # columns w_1..w_4, Gram G
RV2 = (4 - np.sqrt(6)) / 5
RV = np.sqrt(RV2)
sv = RV * np.array([1.0, 0, 0, 0])
tv = (RV / np.sqrt(1.5)) * np.array([0, 1.0, 1, 1])
dv = A @ (sv - tv)
mv = A @ (sv + tv) / 2
SIG = np.array([1.0, -1, -1, -1])
rng = np.random.default_rng(1)


def chord(z):
    s, t = z[:4], z[4:]
    x, y = A @ s, A @ t
    return x, y


def quants(z):
    x, y = chord(z)
    u, m = x - y, (x + y) / 2
    om = np.linalg.norm(u - dv)
    tau = np.linalg.norm(m - mv)
    eps = abs(m @ dv) + om ** 2 / 4
    rho = tau + om / 2
    return {"omega": om, "tau": tau, "eps": eps, "rho": rho, "mlow": np.linalg.norm(m) - om / 2,
            "phi": m @ u, "mnorm": np.linalg.norm(m)}


def run(delta, key, sense, starts=60):
    r = 0.3 + delta
    cons = [
        {"type": "eq", "fun": lambda z: np.sum((A @ (z[:4] - z[4:])) ** 2) - 1},
        {"type": "ineq", "fun": lambda z: r - np.sum((A @ z[:4]) ** 2)},
        {"type": "ineq", "fun": lambda z: r - np.sum((A @ z[4:]) ** 2)},
        {"type": "ineq", "fun": lambda z: SIG * (z[:4] - z[4:])},   # sigma pattern (+,-,-,-)
    ]
    bnds = [(0, 1)] * 8
    best, bz = None, None
    sgn = -1 if sense == "max" else 1
    for _ in range(starts):
        z0 = np.concatenate([sv, tv]) + rng.normal(0, 0.05, 8)
        z0 = np.clip(z0, 0, 1)
        res = minimize(lambda z: sgn * quants(z)[key], z0, method="SLSQP", bounds=bnds, constraints=cons,
                       options={"maxiter": 500, "ftol": 1e-12})
        if not res.success:
            continue
        z = res.x
        x, y = chord(z)
        if abs(np.linalg.norm(x - y) - 1) > 1e-7 or max(x @ x, y @ y) > r + 1e-9 or np.min(SIG * (z[:4] - z[4:])) < -1e-9 or np.min(z) < -1e-9:
            continue
        v = quants(z)[key]
        if best is None or sgn * v < sgn * best:
            best, bz = v, z
    return best, bz


def main():
    print(f"r_vf = {RV2:.9f}  delta_vf = {RV2 - 0.3:.9f}  |m_v|^2 = {mv @ mv:.9f}  |d_v| = {np.linalg.norm(dv):.12f}  <m_v,d_v> = {mv @ dv:.2e}")
    for ds in sys.argv[1:]:
        delta = float(ds)
        out = []
        for key, sense in [("omega", "max"), ("tau", "max"), ("eps", "max"), ("rho", "max"), ("mlow", "min")]:
            v, z = run(delta, key, sense)
            out.append(f"{key}={'NA' if v is None else f'{v:.6f}'}")
        dd = delta - (RV2 - 0.3)
        print(f"delta={delta:.5f} d'={dd:.5f} " + " ".join(out), flush=True)


if __name__ == "__main__":
    main()

