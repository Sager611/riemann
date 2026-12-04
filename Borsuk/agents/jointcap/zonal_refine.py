"""zonal_refine.py (NUMERICAL): local refinement (Powell) of the 5-zero bang-bang zonal body, lam1 piecewise constant on M = 45
pieces (2 deg), starting from the exact bang-bang profile; objective = forced 15 P(N_F) with penalties (zonal.py).
Usage: python zonal_refine.py r"""
import sys
import json
import numpy as np
from scipy.optimize import minimize
r = sys.argv[1]
sys.argv = [sys.argv[0], r, "45", "0", "forced"]
import zonal as Z

a1 = np.pi / 10
C = 1 / (2 * np.cos(a1))
lam = np.array([-0.5] * 9 + [0.5] * 18 + [-0.5] * 18)
x0 = np.concatenate([[-0.5 + C], lam])
v0, viol0, _, _ = Z.objective(x0, detail=True)
print(f"start: {v0:.4f} viol {viol0:.2e}", flush=True)
bounds = [(-0.5, 0.5)] * 46
best = x0
for it in range(3):
    res = minimize(Z.objective, best, method="Powell", bounds=bounds, options={"maxiter": 20000, "xtol": 1e-6, "ftol": 1e-9})
    best = res.x
    v, viol, phi, dphi = Z.objective(best, detail=True)
    zc = np.sign(phi[1:]) != np.sign(phi[:-1])
    print(f"iter {it}: 15 P(N_F) forced = {v:.4f} viol {viol:.2e} zeros {np.round(np.degrees(Z.TH[1:][zc]),1)} slopes {np.round(np.abs(dphi[1:][zc]),3)}", flush=True)
json.dump({"r": r, "x": [float(t) for t in best], "val": float(v), "viol": float(viol)}, open(f"zonal_refine_{r}.json", "w"))

