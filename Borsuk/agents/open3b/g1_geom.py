r"""g1_geom.py - G1 at r = 1/3: minimum b-angle between two points of Omega_3 in the same closed W-Voronoi part at distance >= T,
optionally with min(|u_x|, |u_y|) >= UMIN (to see how far from the pole circle sub-120° pairs can live).  SLSQP multistart.
Usage: g1_geom.py T NSTART UMIN..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
T, NST = float(sys.argv[1]), int(sys.argv[2]); R = 1 / np.sqrt(3); P = c3b.P[:3]; rng = np.random.default_rng(1)
def om(x): return np.r_[R * R - x @ x, 1 - ((x[None] - P) ** 2).sum(1)]
def part0(x): dW = ((x[:2][None] - P[:, :2]) ** 2).sum(1); return np.array([dW[1] - dW[0], dW[2] - dW[0]])
for UMIN in [float(a) for a in sys.argv[3:]]:
    best = (999, None)
    for s in range(NST):
        z0 = np.r_[P[0][:2] * rng.uniform(0, 0.7), rng.normal(size=2) * 0.3, P[0][:2] * rng.uniform(0, 0.7), rng.normal(size=2) * 0.3]
        def cs(z):
            x, y = z[:4], z[4:]
            return np.r_[om(x), om(y), part0(x), part0(y), ((x - y) ** 2).sum() - T * T, x[:2] @ x[:2] - UMIN ** 2, y[:2] @ y[:2] - UMIN ** 2,
                         x[2:] @ x[2:] - 1e-4, y[2:] @ y[2:] - 1e-4]
        def ang(z): x, y = z[2:4], z[6:8]; return np.arccos(np.clip(x @ y / np.linalg.norm(x) / np.linalg.norm(y), -1, 1))
        r = minimize(ang, z0, constraints=[{'type': 'ineq', 'fun': cs}], method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
        if cs(r.x).min() > -1e-9 and ang(r.x) < best[0]: best = (ang(r.x), r.x)
    z = best[1]
    print(f'T {T} min |u| >= {UMIN}: min b-angle {np.degrees(best[0]):.3f} deg; x u {np.round(z[:2], 3)} |b| {np.linalg.norm(z[2:4]):.3f}; y u {np.round(z[4:6], 3)} |b| {np.linalg.norm(z[6:]):.3f}', flush=True)
