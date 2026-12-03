"""nc_eps.py - enlarged covers (open3b): O_k = N°_e1(T_k) ∪ cap°(p̂_k, rho) (k <= 3), O_k = N°_e2(T_k) (k = 4, 5).  Antipodal-free iff
e1, e2 <= (180° − diam T_k)/2 = (180° − arccos(−1/4))/2 = 37.76° and rho + e1 <= 90° (D_k = 90°).  normal4's Prop. NC uses
e1 = e2 = 24.09°, rho = 65.9°; here O_4, O_5 (and the e1/rho split) are enlarged.  Lens cells of NY points (|y| >= RMIN), NB values of β.
Usage: nc_eps.py NY NS NB RMIN"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from scipy.optimize import nnls
from sym_fan import frame
import c3b
NY, NS, NB, RMIN = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); rng = np.random.default_rng(7)
R = 1 / np.sqrt(3); P = c3b.P[:3]; PH = P / R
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
# check diam T_k numerically
V = frame(0.0, 0.3); U = rng.normal(size=(200000, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); k4 = U[np.argmax(U @ V.T, 1) == 3]
G = k4[:3000] @ k4[:3000].T; print('diam T_4 sampled:', round(np.degrees(np.arccos(G.min())), 3), ' arccos(-1/4) =', round(np.degrees(np.arccos(-0.25)), 3), flush=True)
def rows(y):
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
ANG = []
for bb in range(NB):
    pn = make_pn(frame(0.0, 2 * np.pi * bb / NB)); ANG.append(np.stack([np.degrees(np.arccos(np.clip(pn(Pts, k), 0, 1))) for k in range(5)], 1))
Y = np.array(Ys); phi = np.degrees(np.arctan2(Y[:, 3], Y[:, 2]))
for e1, rho, e2 in [(24.0948, 65.9, 24.0948), (24.0948, 65.9, 37.5), (30, 60, 37.5), (37.5, 52.5, 37.5), (15, 75, 37.5), (20, 70, 37.5)]:
    mis = np.zeros((NY, NB), bool)
    for bb in range(NB):
        sl = np.c_[e1 - ANG[bb][:, :3], e2 - ANG[bb][:, 3:]]
        sl[:, :3] = np.maximum(sl[:, :3], rho - capang)
        cs = np.full((NY, 5), np.inf); np.minimum.at(cs, ix, sl); mis[:, bb] = cs.max(1) <= 0
    rel = []
    for i, bb in zip(*np.nonzero(mis)): rel.append((360 * bb / NB - phi[i]) % 360)
    h = np.histogram(rel, bins=12, range=(0, 360))[0] if rel else np.zeros(12, int)
    print(f'e1 {e1:.2f} rho {rho:.1f} e2 {e2:.2f}: misfit (y,β) {mis.mean():.4f}; y misfitting SOME β {mis.any(1).mean():.4f}; max per-y β-fraction {mis.mean(1).max():.3f}; '
          f'per-β min/max {mis.mean(0).min():.4f}/{mis.mean(0).max():.4f}; rel-angle hist (30° bins) {h.tolist()}', flush=True)
