"""T2 (NUMERICAL, SLSQP): sups over BALANCED unit chords (sigma = (+,+,-,-) admissible) of C0 ∩ B(0,R) of the quantities that
Theorem L's necessary event uses. Witness chords are saved so that lower bounds can be re-verified exactly.
Usage: python consts.py r1 r2 ...   -> consts_<r>.json"""
import sys
import json
import numpy as np
from scipy.optimize import minimize
from jc import A, DSIG, M0, X0, Y0, SIG

rng = np.random.default_rng(7)


def quants(z):
    x, y = A @ z[:4], A @ z[4:]
    u, m = x - y, (x + y) / 2
    om = np.linalg.norm(u - DSIG)
    return {"omega": om,
            "rho_d4": np.linalg.norm(m - M0) + om / 2,
            "rho_end": max(np.linalg.norm(x - X0), np.linalg.norm(y - Y0)),
            "eps_d1": abs(m @ DSIG) + om ** 2 / 4,
            "mlow": np.linalg.norm(m) - om / 2,
            "mdotd": abs(m @ DSIG)}


def run(r, key, sense, starts=60):
    cons = [{"type": "eq", "fun": lambda z: np.sum((A @ (z[:4] - z[4:])) ** 2) - 1},
            {"type": "ineq", "fun": lambda z: r - np.sum((A @ z[:4]) ** 2)},
            {"type": "ineq", "fun": lambda z: r - np.sum((A @ z[4:]) ** 2)},
            {"type": "ineq", "fun": lambda z: SIG * (z[:4] - z[4:])}]
    sgn = -1 if sense == "max" else 1
    best = None
    lam = 1 / np.sqrt(5)
    z00 = np.concatenate([lam * np.array([1.0, 1, 0, 0]), lam * np.array([0, 0, 1.0, 1])])
    for k in range(starts):
        z0 = np.clip(z00 + rng.normal(0, 0.03 + 0.15 * k / starts, 8), 0, 1)
        res = minimize(lambda z: sgn * quants(z)[key], z0, method="SLSQP", bounds=[(0, 1)] * 8, constraints=cons,
                       options={"maxiter": 800, "ftol": 1e-13})
        z = res.x
        x, y = A @ z[:4], A @ z[4:]
        ok = (abs(np.linalg.norm(x - y) - 1) < 1e-9 and max(x @ x, y @ y) <= r + 1e-12
              and np.min(SIG * (z[:4] - z[4:])) >= -1e-12 and np.min(z) >= -1e-12)
        if not ok:
            continue
        v = quants(z)[key]
        if best is None or sgn * v < sgn * best[0]:
            best = (v, z)
    return best


for rs in sys.argv[1:]:
    r = float(rs)
    out = {"r": r}
    for key, sense in [("omega", "max"), ("rho_d4", "max"), ("rho_end", "max"), ("eps_d1", "max"), ("mlow", "min"), ("mdotd", "max")]:
        b = run(r, key, sense)
        out[key] = None if b is None else b[0]
        out[key + "_z"] = None if b is None else [float(v) for v in b[1]]
    with open(f"consts_{rs}.json", "w") as f:
        json.dump(out, f)
    print(f"r={r}: " + " ".join(f"{k}={out[k]:.5f}" for k in ["omega", "rho_d4", "rho_end", "eps_d1", "mlow", "mdotd"] if out[k] is not None), flush=True)

