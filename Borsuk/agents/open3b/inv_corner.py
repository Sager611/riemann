"""inv_corner.py - slack of invariant slice cells near the hard corner (|y| -> t*, s -> 1/2, γ -> 0) (open3b).  Dense 2-dim grid of the slice
cell C(y) = {u = (u_W, t e) : s <= t <= s + 1/2, y − u ∈ Ω_3}; best-k slack over the NC(γ) cover (ε* thickening + contact caps).
Usage: inv_corner.py NGRID"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
NG = int(sys.argv[1]); R = 1 / np.sqrt(3); P = c3b.P[:3]; PH = P / R; EPS = np.degrees(np.arccos(np.sqrt(5 / 6))); TS = (np.sqrt(5) - 1) / np.sqrt(6)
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
th = np.radians(np.linspace(0, 90, NG)); ps = np.radians(np.linspace(0, 360, 4 * NG, endpoint=False))
T, S = np.meshgrid(th, ps, indexing='ij'); U = np.c_[(np.cos(T) * np.cos(S)).ravel(), (np.cos(T) * np.sin(S)).ravel(), np.sin(T).ravel(), np.zeros(T.size)]
def slack(y, gam):
    s = y[2]; A = np.vstack([y[None], y[None] - P]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum((y[None] - P) ** 2, 1) / 2]
    m = np.all(U @ A.T >= b - 1e-12, 1) & (U[:, 2] >= s - 1e-12) & (U[:, 2] <= s + 0.5 + 1e-12)
    C = U[m]
    if len(C) == 0: return np.inf, 0
    pn = make_pn(frame(0.0, np.radians(gam)))
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(C, k), 0, 1))) for k in range(5)], 1)
    capang = np.degrees(np.arccos(np.clip(C @ PH.T, -1, 1))); sl[:, :3] = np.maximum(sl[:, :3], 65.9 - capang)
    return sl.min(0).max(), len(C)
best = (np.inf, None)
rng = np.random.default_rng(2)
for it in range(3000):
    s = rng.uniform(0.40, 0.5); ny = rng.uniform(TS, TS + 0.06); wn = np.sqrt(max(ny ** 2 - s ** 2, 0)); ang = np.radians(rng.uniform(90, 150))
    y = np.array([wn * np.cos(ang), wn * np.sin(ang), s, 0.0])
    if np.any(np.sum((y - P) ** 2, 1) > 1): continue
    gam = rng.uniform(0, 40)
    v, n = slack(y, gam)
    if v < best[0]: best = (v, (np.round(y, 4).tolist(), round(np.linalg.norm(y), 4), round(gam, 2), n))
print('least slack near the corner:', round(best[0], 4), 'deg at y, |y|, gamma, #cell points =', best[1], flush=True)
# local refinement around the best
y0, ny0, g0, _ = best[1]; y0 = np.array(y0)
for it in range(2000):
    y = y0 + rng.normal(size=4) * 0.003 * np.r_[1, 1, 1, 0]; gam = g0 + rng.normal() * 1.0
    if y[2] > 0.5 or y[2] <= 0 or np.linalg.norm(y) < TS or np.any(np.sum((y - P) ** 2, 1) > 1) or np.linalg.norm(y) > R: continue
    v, n = slack(y, gam)
    if v < best[0]: best = (v, (np.round(y, 5).tolist(), round(np.linalg.norm(y), 5), round(gam, 3), n)); y0, g0 = y, gam
print('after local search:', round(best[0], 4), 'deg at', best[1], flush=True)
