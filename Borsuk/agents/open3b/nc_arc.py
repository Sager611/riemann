"""nc_arc.py - how much of a Π-orbit kills the misfits? (open3b, proof programme step 2)  For misfit-capable y (nc_lens pool, |b_y| <= 1/2),
add the points y_φ = R_φ y for φ in an arc A = [−L/2, L/2] (sampled every 5°) as extra compatibility constraints on y's partners
(|y_φ − (y − u)| <= 1), recompute y's maximal cell (lens ∩ these constraints) and its misfit β-set.  Reports, per arc length L, the
fraction of these y whose constrained cell still misfits some β.  Usage: nc_arc.py NS NB"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
import c3b
NS, NB = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(8)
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
def rot(t):
    M = np.eye(4); c, s = np.cos(t), np.sin(t); M[2:, 2:] = [[c, -s], [s, c]]; return M
Y = np.load('Borsuk/agents/open3b/out/nc_lens_Y.npy'); mis = np.load('Borsuk/agents/open3b/out/nc_lens_mis.npy')
sel = np.flatnonzero(mis.any(1) & (np.linalg.norm(Y[:, 2:], axis=1) <= 0.5))[:150]
print('misfit-capable y with |b| <= 1/2:', len(sel), flush=True)
def misfit_any(U):
    capang = np.degrees(np.arccos(np.clip(U @ PH.T, -1, 1)))
    for bb in range(NB):
        sl = np.stack([EPS - np.degrees(np.arccos(np.clip(PNS[bb](U, k), 0, 1))) for k in range(5)], 1)
        sl[:, :3] = np.maximum(sl[:, :3], 65.9 - capang)
        if not np.any(np.all(sl > 0, 0)): return True
    return False
for L in (0, 60, 120, 180, 240, 300, 360):
    cnt = 0
    for i in sel:
        y = Y[i]; D = y[None] - P; A = np.vstack([y[None], D]); b = np.r_[(y @ y + 1 - R * R) / 2, np.sum(D * D, 1) / 2]
        phis = np.radians(np.arange(-L / 2, L / 2 + 1e-9, 5.0)) if L > 0 else np.array([])
        if L >= 360: phis = np.radians(np.arange(0, 360, 5.0))
        for ph in phis:
            yp = rot(ph) @ y; d = y - yp                         # |yp − (y − u)| <= 1  <=>  <d, u> >= (|d|^2 − 1 + 1)/2 ... |d + u|^2 <= 1
            A = np.vstack([A, -d]); b = np.r_[b, (d @ d) / 2]      # |d − (−u)|... : |y − u − yp|^2 = |d − u|^2 <= 1  <=>  <d, u> >= |d|^2/2
            A[-1] = d
        c = y / np.linalg.norm(y); U = rng.normal(size=(400 * NS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        U = U[U @ c >= np.cos(np.radians(31))]; U = U[np.all(U @ A.T >= b - 1e-12, 1)][:NS]
        if len(U) and misfit_any(U): cnt += 1
    print(f'arc L = {L:3d} deg: {cnt}/{len(sel)} still misfit some β', flush=True)
