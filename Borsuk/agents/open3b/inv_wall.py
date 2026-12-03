"""inv_wall.py - slice cells S(y) of Π-invariant bodies near the T_1/T_2 W-wall (W-angle 150°) just above the shell |y| = t* (open3b):
misfit depth max over (dense 2-dim grid of the slice) of min_k max_u (−slack_k(u)) for several (|y|, a = |w|, γ).  Positive depth =
S(y) fits no O_k (the INV certificate cannot close there).  Usage: inv_wall.py NGRID"""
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
def slice_cell(y):
    s = y[2]; th = np.arcsin(np.clip(np.linspace(s, min(1, s + 0.5), NG), -1, 1)); ps = np.radians(np.linspace(0, 360, 4 * NG, endpoint=False))
    T, S = np.meshgrid(th, ps, indexing='ij'); U = np.c_[(np.cos(T) * np.cos(S)).ravel(), (np.cos(T) * np.sin(S)).ravel(), np.sin(T).ravel(), np.zeros(T.size)]
    Z = y[None] - U; ok = (np.sum(Z * Z, 1) <= R * R + 1e-12) & np.all(((Z[:, None] - P[None]) ** 2).sum(-1) <= 1 + 1e-12, 1)
    return U[ok]
def depth(U, gam):
    pn = make_pn(frame(0.0, np.radians(gam)))
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(U, k), 0, 1))) for k in range(5)], 1)
    capang = np.degrees(np.arccos(np.clip(U @ PH.T, -1, 1))); sl[:, :3] = np.maximum(sl[:, :3], 65.9 - capang)
    return (-sl).max(0).min()          # > 0: misfit at this gamma
wa = np.radians(150.0)
print(f't* = {TS:.5f}, eps* = {EPS:.4f} deg', flush=True)
for ny in (TS + 0.002, TS + 0.01, TS + 0.03, TS + 0.06):
    for a in (0.15, 0.25, 0.35, 0.42):
        if a >= ny: continue
        s = np.sqrt(ny * ny - a * a)
        if s > 0.5: continue
        y = np.array([a * np.cos(wa), a * np.sin(wa), s, 0.0])
        if np.any(np.sum((y - P) ** 2, 1) > 1) or np.linalg.norm(y) > R: continue
        U = slice_cell(y)
        if len(U) == 0: continue
        ds = [depth(U, g) for g in (0, 30, 60, 90, 120, 150, 180)]
        print(f'|y| = {ny:.4f} |w| = {a:.2f} s = {s:.3f}: slice points {len(U)}, misfit depth over gamma 0..180 step 30: {np.round(ds, 3).tolist()}', flush=True)
