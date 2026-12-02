"""nc_cells.py - which BIG cells misfit the NC(β) cover? (open3b)  Candidate cells of circumsphere crux points y (direction ŷ in the
spherical part D of Omega_3: W-part in the contact triangle): (a) full caps cap(ŷ, 30°) (the largest possible cell, Lemma: cells of
circumsphere points lie in cap(ŷ, 30°)); (b) 60° arcs = diameters of that cap (random tangent direction); (c) 48° arcs (circumradius
24°) through ŷ.  For each: fraction of (ŷ, β) with NO fitting k; ŷ uniform on D restricted to angle > 35.9° from every contact (closer
cells fit the contact caps).  Usage: nc_cells.py NY NB"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
NY, NB = int(sys.argv[1]), int(sys.argv[2]); rng = np.random.default_rng(5)
EPS = np.degrees(np.arccos(np.sqrt(5 / 6)))
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]
SUBS = [s for r_ in range(1, 5) for s in itertools.combinations(range(4), r_)]
def make_pn(V):
    GEN = [np.array([-V[m] for m in range(5) if m != k]) for k in range(5)]
    PRE = [[(np.linalg.inv(G[list(s)] @ G[list(s)].T) @ G[list(s)], G[list(s)]) for s in SUBS] for G in GEN]
    def pn(X, k):
        G = GEN[k]; best = np.zeros(len(X)); done = np.all(X @ G.T <= 1e-14, 1)
        for M, Gs in PRE[k]:
            lam = X @ M.T; P = lam @ Gs; Rr = X - P
            ok = np.all(lam >= -1e-12, 1) & np.all(Rr @ G.T <= 1e-10, 1) & ~done
            best[ok] = np.linalg.norm(P[ok], axis=1); done |= ok
        return best
    return pn
# directions in D: unit (w', π') with <w', p̂_k> >= -1/2 for all k, angle to every contact > 35.9°
Y = rng.normal(size=(20 * NY, 4)); Y /= np.linalg.norm(Y, axis=1, keepdims=True)
Y = Y[np.all(Y @ PH.T >= -0.5, 1) & np.all(Y @ PH.T < np.cos(np.radians(35.9)), 1)][:NY]
def tangent(y):
    t = rng.normal(size=4); t -= (t @ y) * y; return t / np.linalg.norm(t)
def cap_pts(y, rad, m=60):
    B = np.linalg.svd(y[None])[2][1:]                     # basis of y^perp
    U = rng.normal(size=(m, 3)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    a = np.radians(rad); P = np.cos(a) * y[None] + np.sin(a) * (U @ B)
    return P                                               # boundary of the cap (extreme points suffice for a convex target? no: sample boundary)
cells = {'cap30': [], 'arc60': [], 'arc48': []}
for y in Y:
    cells['cap30'].append(np.vstack([y[None], cap_pts(y, 30.0)]))
    t = tangent(y); ph = np.radians(np.linspace(-30, 30, 13)); cells['arc60'].append(np.cos(ph)[:, None] * y + np.sin(ph)[:, None] * t)
    t = tangent(y); ph = np.radians(np.linspace(-24, 24, 11)); cells['arc48'].append(np.cos(ph)[:, None] * y + np.sin(ph)[:, None] * t)
for name, L in cells.items():
    P = np.vstack(L); m = len(L[0]); capang = np.degrees(np.arccos(np.clip(P @ PH.T, -1, 1)))
    mis = np.zeros((len(L), NB), bool)
    for bb in range(NB):
        pn = make_pn(frame(0.0, 2 * np.pi * bb / NB))
        sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(P, k), 0, 1))) for k in range(5)], 1)
        sl[:, :3] = np.maximum(sl[:, :3], 65.9 - capang)
        cs = sl.reshape(len(L), m, 5).min(1); mis[:, bb] = cs.max(1) <= 0
    frac = mis.mean(); always = mis.all(1).mean(); per_y = mis.mean(1)
    print(f'{name}: misfit fraction over (ŷ, β) {frac:.4f}; cells misfitting EVERY β {always:.4f}; max over ŷ of the misfit β-fraction {per_y.max():.3f}', flush=True)
