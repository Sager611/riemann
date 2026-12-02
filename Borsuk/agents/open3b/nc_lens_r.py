"""nc_lens.py - crux LENSES L(y) = {u ∈ S³ : y − u ∈ Omega_3} (the largest possible cell at y in any crux body, normal4 FIXED_FAMILY
Lemma 1) against the NC(β) cover (open3b).  y sampled in Omega_3 with |y| >= RMIN; lens sampled (rejection in cap(ŷ, 31°) + LDP point).
Reports the misfit fraction over (y, β), the fraction of y misfitting EVERY β, and per β the misfit count.  Usage: nc_lens.py NY NS NB RMIN [r]  (r: equilateral contacts at radius sqrt r; default 1/3)"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b'); sys.path.insert(0, 'Borsuk/agents/open3b/nrm')
import numpy as np
from scipy.optimize import nnls
from sym_fan import frame
import c3b
NY, NS, NB, RMIN = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); rng = np.random.default_rng(7)
RR = float(sys.argv[5]) if len(sys.argv) > 5 else 1 / 3
R = np.sqrt(RR); P = c3b.P[:3] / np.sqrt(1 / 3) * R; EPS = np.degrees(np.arccos(np.sqrt(5 / 6)))
PH = P / R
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
def rows(y):     # u in L(y):  <y, u> >= (|y|^2 + 1 - R^2)/2 ;  <y - p_k, u> >= |y - p_k|^2 / 2
    D = y[None] - P; A = np.vstack([y[None], D]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2]; return A, b
def ldp_pt(A, b):
    E = np.vstack([A.T, b[None]]); f = np.zeros(5); f[4] = 1.0
    lam, _ = nnls(E, f, maxiter=500); rr = E @ lam - f
    if abs(rr[4]) < 1e-15: return None
    u = -rr[:4] / rr[4]; return u / np.linalg.norm(u) if u @ u <= 1 + 1e-9 else None
Ys = []; Ls = []
while len(Ys) < NY:
    y = rng.normal(size=4); y /= np.linalg.norm(y); y *= R * rng.uniform(RMIN / R, 1) ** 0.25
    if np.any(np.sum((y - P) ** 2, 1) > 1): continue
    A, b = rows(y); u0 = ldp_pt(A, b)
    if u0 is None: continue
    c = y / np.linalg.norm(y); U = rng.normal(size=(80 * NS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    U = U[U @ c >= np.cos(np.radians(31))]; U = U[np.all(U @ A.T >= b - 1e-12, 1)][:NS]
    Ys.append(y); Ls.append(np.vstack([u0[None], U]))
m = np.array([len(L) for L in Ls]); Pts = np.vstack(Ls); ix = np.repeat(np.arange(NY), m)
capang = np.degrees(np.arccos(np.clip(Pts @ PH.T, -1, 1)))
mis = np.zeros((NY, NB), bool)
for bb in range(NB):
    pn = make_pn(frame(0.0, 2 * np.pi * bb / NB))
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(Pts, k), 0, 1))) for k in range(5)], 1)
    sl[:, :3] = np.maximum(sl[:, :3], 65.9 - capang)
    cs = np.full((NY, 5), np.inf); np.minimum.at(cs, ix, sl); mis[:, bb] = cs.max(1) <= 0
Y = np.array(Ys); ang = np.degrees(np.arccos(np.clip((Y / np.linalg.norm(Y, axis=1, keepdims=True)) @ PH.T, -1, 1))).min(1)
print(f'r = {RR:.4f}: lenses of {NY} points y (|y| >= {RMIN}): misfit fraction over (y, β) {mis.mean():.4f}; y misfitting EVERY β {mis.all(1).mean():.4f}; '
      f'y misfitting SOME β {mis.any(1).mean():.4f}; per-β misfit fraction min/max {mis.mean(0).min():.4f}/{mis.mean(0).max():.4f}', flush=True)
bad = mis.any(1)
if bad.any(): print(f'  misfit-capable y: |y| range [{np.linalg.norm(Y[bad],axis=1).min():.4f}, {np.linalg.norm(Y[bad],axis=1).max():.4f}], angle to nearest contact [{ang[bad].min():.1f}, {ang[bad].max():.1f}] deg', flush=True)
if len(sys.argv) <= 5: np.save('Borsuk/agents/open3b/out/nc_lens_Y.npy', Y); np.save('Borsuk/agents/open3b/out/nc_lens_mis.npy', mis)
