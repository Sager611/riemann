"""fixfan2.py - EXACT-ish diameters of the cells of a fixed central fan intersected with the outer body Ω(r) = B(0,√r) ∩ ⋂ B(p_k,1)
(equilateral contacts), via SLSQP maximisation of |x − y|² over x, y ∈ cell ∩ Ω from the cell's three long-diagonal starts (opposite edge
midpoints, scaled to the sphere) plus random starts; a fixed fan splits EVERY admissible set at r iff all cells ∩ Ω have diameter < 1
(cells ∩ Ω are convex: diameter >= 1 gives an exact unit pair).  Frame search: random + local, minimising the max cell diameter.
Usage: fixfan2.py r NREST NSTEP NRAND"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
from sym_fan import frame
r, NREST, NSTEP, NRAND = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(9)
s = np.sqrt(r); ph = np.radians([90, 210, 330]); PH = np.c_[np.cos(ph), np.sin(ph), np.zeros(3), np.zeros(3)]; P = s * PH
def cell_diam(V, k):
    F = np.array([V[k] - V[j] for j in range(5) if j != k])          # cone: F x >= 0
    cons = [{'type': 'ineq', 'fun': lambda z, F=F: np.r_[F @ z[:4], F @ z[4:]], 'jac': lambda z, F=F: np.block([[F, np.zeros((4, 4))], [np.zeros((4, 4)), F]])},
            {'type': 'ineq', 'fun': lambda z: np.r_[r - z[:4] @ z[:4], r - z[4:] @ z[4:], [1 - (z[:4] - p) @ (z[:4] - p) for p in P], [1 - (z[4:] - p) @ (z[4:] - p) for p in P]]}]
    obj = lambda z: -((z[:4] - z[4:]) @ (z[:4] - z[4:])); jac = lambda z: np.r_[-2 * (z[:4] - z[4:]), 2 * (z[:4] - z[4:])]
    others = [j for j in range(5) if j != k]; starts = []
    for a, b in itertools.combinations(others, 2):
        c, d = [j for j in others if j not in (a, b)]
        m1 = -(V[a] + V[b]); m2 = -(V[c] + V[d]); starts.append(np.r_[0.97 * s * m1 / np.linalg.norm(m1), 0.97 * s * m2 / np.linalg.norm(m2)])
    for _ in range(NRAND):
        z = rng.normal(size=8); starts.append(z / np.linalg.norm(z) * 0.5)
    best = 0.0
    for z0 in starts:
        res = minimize(obj, z0, jac=jac, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
        z = res.x; x, y = z[:4], z[4:]
        feas = all(F @ x >= -1e-9) and all(F @ y >= -1e-9) and x @ x <= r + 1e-9 and y @ y <= r + 1e-9 and all(((x - P) ** 2).sum(1) <= 1 + 1e-9) and all(((y - P) ** 2).sum(1) <= 1 + 1e-9)
        if feas: best = max(best, float(np.sqrt((x - y) @ (x - y))))
    return best
def score(V): return max(cell_diam(V, k) for k in range(5))
V0 = frame(0.0, 0.0)
def haar():
    A = rng.normal(size=(4, 4)); Qm, Rm = np.linalg.qr(A); return Qm * np.sign(np.diag(Rm))
print(f'r = {r}: random frames max cell diameter:', [round(score(V0 @ haar().T), 4) for _ in range(4)], flush=True)
best = (9, None)
for rr in range(NREST):
    Q = haar(); sc = score(V0 @ Q.T); step = 0.15
    for t in range(NSTEP):
        A = rng.normal(size=(4, 4)) * step; Q2 = expm(A - A.T) @ Q; s2 = score(V0 @ Q2.T)
        if s2 < sc: Q, sc = Q2, s2
        elif t % 20 == 19: step *= 0.7
    if sc < best[0]: best = (sc, Q)
    print(f'  restart {rr}: max cell diameter {sc:.5f} (best {best[0]:.5f})', flush=True)
np.save(f'Borsuk/agents/open3b/out/fixfan2_r{r}_bestQ.npy', best[1])
