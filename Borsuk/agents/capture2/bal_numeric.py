"""NUMERICAL (SLSQP): true sups over BALANCED unit chords (sigma = (+,+,-,-)) of C0 ∩ B(0,R) of the quantities that
Theorem L's layer argument needs (agent capture2). Compare with the Lemma-C formula values (thmL_probe.out).
Usage: python bal_numeric.py delta ..."""
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import sqrtm

G = (5 * np.eye(4) - np.ones((4, 4))) / 4
A = np.real(sqrtm(G))
lam = 1 / np.sqrt(5)
SIG = np.array([1.0, 1, -1, -1])
dsig = lam * A @ SIG
m0 = (lam / 2) * A @ np.ones(4)
x0 = m0 + dsig / 2
s0 = np.sqrt(1 / 20)
rng = np.random.default_rng(3)


def q(z):
    x, y = A @ z[:4], A @ z[4:]
    u, m = x - y, (x + y) / 2
    om = np.linalg.norm(u - dsig)
    return {"omega": om, "tau": np.linalg.norm(m - m0), "rho": np.linalg.norm(m - m0) + om / 2,
            "eps": abs(m @ dsig) + om ** 2 / 4, "hubrho": np.linalg.norm(x - x0), "hubeps": abs(x @ dsig - 0.5),
            "mlow": np.linalg.norm(m) - om / 2, "hubd": np.linalg.norm(x - dsig)}


def run(delta, key, sense, hub=False, starts=80):
    r = 0.3 + delta
    R = np.sqrt(r)
    cons = [{"type": "eq", "fun": lambda z: np.sum((A @ (z[:4] - z[4:])) ** 2) - 1},
            {"type": "ineq", "fun": lambda z: r - np.sum((A @ z[:4]) ** 2)},
            {"type": "ineq", "fun": lambda z: r - np.sum((A @ z[4:]) ** 2)},
            {"type": "ineq", "fun": lambda z: SIG * (z[:4] - z[4:])}]
    if hub:   # rigid direction d_sigma must be a diameter direction of the hub completion: |x - d_sigma| <= R
        cons.append({"type": "ineq", "fun": lambda z: r - np.sum((A @ z[:4] - dsig) ** 2)})
    sgn = -1 if sense == "max" else 1
    best = None
    z00 = np.concatenate([lam * np.array([1.0, 1, 0, 0]), lam * np.array([0, 0, 1.0, 1])])
    for _ in range(starts):
        z0 = np.clip(z00 + rng.normal(0, 0.12, 8), 0, 1)
        res = minimize(lambda z: sgn * q(z)[key], z0, method="SLSQP", bounds=[(0, 1)] * 8, constraints=cons,
                       options={"maxiter": 600, "ftol": 1e-12})
        z = res.x
        x, y = A @ z[:4], A @ z[4:]
        ok = (abs(np.linalg.norm(x - y) - 1) < 1e-7 and max(x @ x, y @ y) <= r + 1e-9 and np.min(SIG * (z[:4] - z[4:])) >= -1e-9
              and np.min(z) >= -1e-9 and (not hub or np.sum((x - dsig) ** 2) <= r + 1e-9))
        if not ok:
            continue
        v = q(z)[key]
        if best is None or sgn * v < sgn * best[0]:
            best = (v, z)
    return best


for ds in sys.argv[1:]:
    d = float(ds)
    out = []
    for key, sense, hub in [("omega", "max", False), ("tau", "max", False), ("rho", "max", False), ("eps", "max", False),
                            ("mlow", "min", False), ("hubrho", "max", True), ("hubeps", "max", True)]:
        b = run(d, key, sense, hub)
        out.append(f"{key}{'(hub)' if hub else ''}={'NA' if b is None else f'{b[0]:.5f}'}")
    print(f"delta={d:.4f} r={0.3+d:.4f} s0={s0:.5f}: " + " ".join(out), flush=True)

