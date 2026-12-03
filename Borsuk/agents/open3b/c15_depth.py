"""c15_depth.py - misfit DEPTH of C15* against NC(β) (open3b): depth_i(β) = min_k max_{u ∈ W_i} (−slack_k(u, β)) for the witnessed vertex
set W_i of pole i (ŷ_i, three crowns, two poles); C15* misfits at β iff max_i depth_i(β) > 0.  slack is 1-Lipschitz in β, so a grid
with spacing h and min_β max_i depth_i > h/2 proves 'every β blocked' (up to float error).  Usage: c15_depth.py STEP"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
STEP = float(sys.argv[1])
R = 1 / np.sqrt(3); P = c3b.P[:3]; PH = P / R; EPS = np.degrees(np.arccos(np.sqrt(5 / 6)))
SUBS = [s for r_ in range(1, 5) for s in itertools.combinations(range(4), r_)]
def make_pn(V):
    GEN = [np.array([-V[m] for m in range(5) if m != k]) for k in range(5)]
    PRE = [[(np.linalg.inv(G[list(s)] @ G[list(s)].T) @ G[list(s)], G[list(s)]) for s in SUBS] for G in GEN]
    def pn(X, k):
        G = GEN[k]; best = np.zeros(len(X)); done = np.all(X @ G.T <= 1e-14, 1)
        for M, Gs in PRE[k]:
            lam = X @ M.T; Pp = lam @ Gs; Rr = X - Pp
            ok = np.all(lam >= -1e-12, 1) & np.all(Rr @ G.T <= 1e-10, 1) & ~done
            best[ok] = np.linalg.norm(Pp[ok], axis=1); done |= ok
        return best
    return pn
def slacks(U, beta_deg):
    pn = make_pn(frame(0.0, np.radians(beta_deg)))
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(U, k), 0, 1))) for k in range(5)], 1)
    capang = np.degrees(np.arccos(np.clip(U @ PH.T, -1, 1))); sl[:, :3] = np.maximum(sl[:, :3], 65.9 - capang); return sl
X = np.load('Borsuk/agents/open3b/out/p3c.npy'); D = np.sqrt(c3b.dist2(X))
W = []
for i in (3, 4, 5):
    part = np.flatnonzero(np.abs(D[i] - 1) < 1e-9)
    Wv = np.vstack([X[i] / np.linalg.norm(X[i])] + [X[i] - X[j] for j in part]); W.append(Wv / np.linalg.norm(Wv, axis=1, keepdims=True))
grid = np.arange(0, 360, STEP); dep = np.zeros((3, len(grid)))
for t, b in enumerate(grid):
    for i in range(3):
        sl = slacks(W[i], b); dep[i, t] = (-sl).max(0).min()
best = dep.max(0); j = np.argmin(best)
print(f'grid step {STEP}°: min over β of max_i depth_i = {best[j]:.4f}° at β = {grid[j]:.3f}; (need > step/2 = {STEP/2})', flush=True)
for b0 in [0, 30, 56, 57, 60, 63, 64, 90, 120]:
    t = int(round(b0 / STEP)) % len(grid); print(f'  β {grid[t]:6.2f}: depths {np.round(dep[:, t], 3).tolist()}', flush=True)
# pole 0 blocked intervals
B = dep[0] > 0; edges = np.flatnonzero(np.diff(np.r_[B[-1], B].astype(int)))
print('pole-0 blocked-set boundaries (grid):', np.round(grid[edges], 3).tolist(), flush=True)
np.save('Borsuk/agents/open3b/out/c15_depth.npy', np.vstack([grid, dep]))
