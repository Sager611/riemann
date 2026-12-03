"""c15_depth.py - misfit DEPTH of C15* against NC(β) (open3b): depth_i(β) = min_k max_{u ∈ W_i} (−slack_k(u, β)) for the witnessed vertex
set W_i of pole i (ŷ_i, three crowns, two poles); C15* misfits at β iff max_i depth_i(β) > 0.  slack is 1-Lipschitz in β, so a grid
with spacing h and min_β max_i depth_i > h/2 proves 'every β blocked' (up to float error).  Usage: c15_depth.py STEP"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
STEP = float(sys.argv[1]); ALPHAS = [float(a) for a in sys.argv[2].split(",")] if len(sys.argv) > 2 else [0.0]; CAPR = float(sys.argv[3]) if len(sys.argv) > 3 else 65.9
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
def slacks(U, beta_deg, alpha=0.0):
    pn = make_pn(frame(alpha, np.radians(beta_deg)))
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(U, k), 0, 1))) for k in range(5)], 1)
    capang = np.degrees(np.arccos(np.clip(U @ PH.T, -1, 1))); sl[:, :3] = np.maximum(sl[:, :3], CAPR - capang); return sl
X = np.load('Borsuk/agents/open3b/out/p3c.npy'); D = np.sqrt(c3b.dist2(X))
W = []
for i in (3, 4, 5):
    part = np.flatnonzero(np.abs(D[i] - 1) < 1e-9)
    Wv = np.vstack([X[i] / np.linalg.norm(X[i])] + [X[i] - X[j] for j in part]); W.append(Wv / np.linalg.norm(Wv, axis=1, keepdims=True))
grid = np.arange(0, 360, STEP)
for al in ALPHAS:
    dep = np.zeros((3, len(grid)))
    for t, b in enumerate(grid):
        for i in range(3):
            sl = slacks(W[i], b, al); dep[i, t] = (-sl).max(0).min()
    best = dep.max(0); j = np.argmin(best)
    print(f'alpha {al:6.1f}° cap {CAPR}°: min over β of max_i depth_i = {best[j]:.4f}° at β = {grid[j]:.2f} (grid {STEP}°; blocked everywhere: {best[j] > STEP / 2})', flush=True)
