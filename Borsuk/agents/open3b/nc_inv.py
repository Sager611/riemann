"""nc_inv.py - Conjecture NC for Π-ROTATION-INVARIANT crux bodies (open3b N6).  In an invariant body every diametral pair (y, z) has
opposite (or zero) Π-parts (the whole Π-orbits of y and z must stay within distance 1: |w_y − w_z|² + (|b_y| + |b_z|)² <= 1), so the
cell of y = (w, b), b ≠ 0, consists of u = y − z with u_Π = t b̂ and t >= |b| (z's Π-part (|b| − t) b̂ is opposite or zero), and the
body fits NC(β) for one β iff for all β.  Orbit diameters: every point has |b| <= 1/2, so also t <= |b| + 1/2.  So it suffices that every slice lens
L_inv(y) = {u ∈ L(y) : u_Π = t b̂, t >= 0} fits O_k(β) for every relative angle β − φ_y.  Sample y ∈ Omega_3 near the circumsphere with
b̂ = e3 (φ_y = 0) and test all β on a grid.  Usage: nc_inv.py NY NS NB RMIN"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
NY, NS, NB, RMIN = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); rng = np.random.default_rng(9)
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
PNS = [make_pn(frame(0.0, 2 * np.pi * bb / NB)) for bb in range(NB)]
Ys, Ls = [], []
while len(Ys) < NY:
    w = rng.normal(size=2); s = abs(rng.normal()); v = np.r_[w, s]; v /= np.linalg.norm(v); v *= R * rng.uniform(RMIN / R, 1) ** 0.3
    y = np.r_[v[0], v[1], v[2], 0.0]                        # b = s e3
    if np.any(np.sum((y - P) ** 2, 1) > 1) or y[2] < 1e-6 or y[2] > 0.5: continue
    D = y[None] - P; A = np.vstack([y[None], D]); bb_ = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2]
    # sample the slice: u = (u1, u2, t, 0), t >= 0, |u| = 1
    U = rng.normal(size=(400 * NS, 3)); U[:, 2] = np.abs(U[:, 2]); U /= np.linalg.norm(U, axis=1, keepdims=True)
    U4 = np.c_[U, np.zeros(len(U))]; U4 = U4[np.all(U4 @ A.T >= bb_ - 1e-12, 1) & (U4[:, 2] >= y[2] - 1e-12) & (U4[:, 2] <= y[2] + 0.5 + 1e-12)][:NS]
    if len(U4) < 1: continue
    Ys.append(y); Ls.append(U4)
m = np.array([len(L) for L in Ls]); Pts = np.vstack(Ls); ix = np.repeat(np.arange(len(Ys)), m)
capang = np.degrees(np.arccos(np.clip(Pts @ PH.T, -1, 1)))
mis = np.zeros((len(Ys), NB), bool); slk = np.zeros((len(Ys), NB))
for bb in range(NB):
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(PNS[bb](Pts, k), 0, 1))) for k in range(5)], 1)
    sl[:, :3] = np.maximum(sl[:, :3], 65.9 - capang)
    cs = np.full((len(Ys), 5), np.inf); np.minimum.at(cs, ix, sl); mis[:, bb] = cs.max(1) <= 0; slk[:, bb] = cs.max(1)
Y = np.array(Ys)
print(f'invariant-body slice lenses: {len(Ys)} points (|y| >= {RMIN}); misfit at SOME relative angle: {mis.any(1).mean():.4f} '
      f'({mis.any(1).sum()} points) — each such point gives a Π-invariant crux SET whose maximal cells misfit NC at every β', flush=True)
if mis.any():
    bad = mis.any(1)
    print('  examples y (w1, w2, s):', np.round(Y[bad][:5, :3], 4).tolist(), ' misfit β counts', mis[bad].sum(1)[:5].tolist(), flush=True)
np.save('Borsuk/agents/open3b/out/nc_inv_Y.npy', Y); np.save('Borsuk/agents/open3b/out/nc_inv_mis.npy', mis)
i, j = np.unravel_index(np.argmin(slk), slk.shape)
print(f'  least best-k slack over all (y, angle): {slk.min():.3f} deg at y = {np.round(Y[i, :3], 4).tolist()} (|y| {np.linalg.norm(Y[i]):.4f}), relative angle {360 * j / NB:.1f}', flush=True)
print('  slack quantiles over (y, angle):', np.round(np.quantile(slk, [0, 0.001, 0.01, 0.1, 0.5]), 3).tolist(), flush=True)
