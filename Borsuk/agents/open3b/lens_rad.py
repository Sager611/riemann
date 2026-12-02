"""lens_rad.py - largest circumradius of crux LENSES L(y) = {u : y − u ∈ Ω₃} that are NOT inside a contact cap cap(p̂_k, 65.9°)
(open3b; equilateral contacts at radius sqrt r).  If it is < ε* = 24.0948°, then for that r EVERY cell of EVERY crux body either has
circumradius < ε* (fits N°_ε*(T_j) for the T_j holding its circumcentre, any frame) or lies in a contact cap — so the FIXED cover NC(β₀)
fits every body (Prop. N): Open3 at that r with a fixed normal rule.  Circumradius by minimax over lens samples (SLSQP on the centre).
Usage: lens_rad.py NY NS r..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
import c3b
NY, NS = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(12); EPS = np.degrees(np.arccos(np.sqrt(5 / 6)))
def circumrad(U):
    c0 = U.mean(0); c0 /= np.linalg.norm(c0)
    f = lambda z: z[-1]
    cons = [{'type': 'ineq', 'fun': lambda z: U @ (z[:4] / np.linalg.norm(z[:4])) - np.cos(z[-1])}]
    best = np.degrees(np.arccos(np.clip(U @ c0, -1, 1)).max())
    o = minimize(f, np.r_[c0, np.radians(best)], constraints=cons, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    if o.success: best = min(best, np.degrees(o.x[-1]))
    return best
for RR in map(float, sys.argv[3:]):
    R = np.sqrt(RR); P = c3b.P[:3] / np.sqrt(1 / 3) * R; PH = P / R
    thmax = np.degrees(np.arccos(1 / (2 * R))); worst = (0, None, None); nb = 0
    cnt = 0
    while cnt < NY:
        y = rng.normal(size=4); y /= np.linalg.norm(y); y *= R * rng.uniform(0.85, 1) ** 0.2
        if rng.random() < 0.5: y *= R / np.linalg.norm(y)                    # half exactly on the sphere
        if np.any(np.sum((y - P) ** 2, 1) > 1): continue
        D = y[None] - P; A = np.vstack([y[None], D]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2]
        c = y / np.linalg.norm(y); U = rng.normal(size=(300 * NS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        U = U[U @ c >= np.cos(np.radians(thmax + 1))]; U = U[np.all(U @ A.T >= b - 1e-12, 1)][:NS]
        if len(U) < 4: continue
        cnt += 1
        incap = np.any(np.all(np.degrees(np.arccos(np.clip(U @ PH.T, -1, 1))) < 65.9, 0))
        if incap: continue
        nb += 1; rho = circumrad(U)
        if rho > worst[0]: worst = (rho, y.copy(), np.degrees(np.arccos(np.clip(PH @ c, -1, 1))).min())
    print(f'r = {RR:.4f} (cap radius θ_max {thmax:.2f}°): {nb}/{NY} lenses not in a contact cap; largest circumradius {worst[0]:.3f}° '
          f'(vs ε* {EPS:.3f}°) at |y| {np.linalg.norm(worst[1]):.4f}, {worst[2]:.1f}° from the nearest contact', flush=True)
