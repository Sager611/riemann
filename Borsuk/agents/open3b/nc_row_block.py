"""nc_row_block.py - exact admissible NC blockers along the row (open3b, review 0012): equilateral contacts p_k = sqrt(r) p̂_k, poles
y = (0, s e(φ)) on the circumsphere (s = sqrt r) at the Π-angles PHIS, each with W-crowns y − (−a p̂_k, c b̂) (k = 1..3) and Π-crowns
y − (0, e(φ ± θ)), θ = arccos(1/(2s)) (lens radius; a = sin θ, c = cos θ), all on the circumsphere.  Checks admissibility (diameter <= 1,
inside B(0, s) and B(p_k, 1)); witnessed cells = unit-partner directions + ŷ (circumsphere); misfit depth of every point at every β of
a grid for the anchored frame (α = 0, caps 180 − ε* − 90 = 65.9°), and min_β max_y depth (> step/2 => all β blocked, Lipschitz-1).
Usage: nc_row_block.py r STEP PHIS(comma, deg) [DFR = Π-crown angle as a fraction of θ]"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
r, STEP = float(sys.argv[1]), float(sys.argv[2]); PHIS = [float(x) for x in sys.argv[3].split(',')]; DFR = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0; CAP = 90 - np.degrees(np.arccos(np.sqrt(5 / 6)))
EPS = np.degrees(np.arccos(np.sqrt(5 / 6))); s = np.sqrt(r); th = np.arccos(1 / (2 * s)); a, c = np.sin(th), np.cos(th)
ph = np.radians([90, 210, 330]); PH = np.c_[np.cos(ph), np.sin(ph), np.zeros(3), np.zeros(3)]; P = s * PH
SUBS = [q for r_ in range(1, 5) for q in itertools.combinations(range(4), r_)]
def make_pn(V):
    GEN = [np.array([-V[m] for m in range(5) if m != k]) for k in range(5)]
    PRE = [[(np.linalg.inv(G[list(q)] @ G[list(q)].T) @ G[list(q)], G[list(q)]) for q in SUBS] for G in GEN]
    def pn(X, k):
        G = GEN[k]; best = np.zeros(len(X)); done = np.all(X @ G.T <= 1e-14, 1)
        for M, Gs in PRE[k]:
            lam = X @ M.T; Pp = lam @ Gs; Rr = X - Pp
            ok = np.all(lam >= -1e-12, 1) & np.all(Rr @ G.T <= 1e-10, 1) & ~done
            best[ok] = np.linalg.norm(Pp[ok], axis=1); done |= ok
        return best
    return pn
pts = [p for p in P]
for f in PHIS:
    e = np.array([np.cos(np.radians(f)), np.sin(np.radians(f))]); y = np.r_[0, 0, s * e]; pts.append(y)
    for k in range(3): pts.append(y - np.r_[-a * PH[k, :2], c * e])
    for sg in (+1, -1):
        g = np.radians(f) + sg * th * DFR; pts.append(y - np.r_[0, 0, np.cos(g), np.sin(g)])
X = np.array(pts)
# merge duplicates
keep = []
for i in range(len(X)):
    if all(np.linalg.norm(X[i] - X[j]) > 1e-9 for j in keep): keep.append(i)
X = X[keep]; n = len(X)
D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0)); nrm = np.linalg.norm(X, axis=1); dk = np.sqrt(((X[:, None] - P[None]) ** 2).sum(-1))
print(f'r = {r}: s = {s:.5f}, lens radius θ = {np.degrees(th):.3f}° (ε* = {EPS:.3f}°); {n} points; diam = {D.max():.12f}; max|x| - s = {(nrm - s).max():.2e}; '
      f'max dist to contacts = {dk.max():.12f}; unit pairs {int((np.abs(D - 1) < 1e-9).sum() // 2)}', flush=True)
adm = D.max() <= 1 + 1e-12 and (nrm - s).max() <= 1e-12 and dk.max() <= 1 + 1e-12
if not adm:
    I, J = np.nonzero(np.triu(D > 1 + 1e-12, 1)); print('  NOT admissible; offending pairs (first 6):', [(int(i), int(j), round(float(D[i, j]), 5)) for i, j in zip(I[:6], J[:6])], flush=True)
W = []
for i in range(n):
    dirs = [X[i] - X[j] for j in range(n) if abs(D[i, j] - 1) < 1e-9]
    if abs(nrm[i] - s) < 1e-9: dirs.append(X[i] / s)
    if len(dirs) >= 2: W.append(np.array(dirs) / np.linalg.norm(dirs, axis=1, keepdims=True))
allp = np.vstack(W); ix = np.repeat(np.arange(len(W)), [len(w) for w in W]); capang = np.degrees(np.arccos(np.clip(allp @ PH.T, -1, 1)))
grid = np.arange(0, 360, STEP); best = np.zeros(len(grid))
for t, b in enumerate(grid):
    pn = make_pn(frame(0.0, np.radians(b)))
    sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(allp, k), 0, 1))) for k in range(5)], 1); sl[:, :3] = np.maximum(sl[:, :3], CAP - capang)
    dep = np.full((len(W), 5), -np.inf); np.maximum.at(dep, ix, -sl); best[t] = dep.min(1).max()
j = int(np.argmin(best)); B = best > 0
print(f'  {len(W)} witnessed cells; min over β of max depth = {best[j]:.4f}° at β = {grid[j]:.2f}; blocked fraction {B.mean():.4f}; '
      f'ALL β blocked (Lipschitz): {bool(best[j] > STEP / 2) and adm}', flush=True)
if not B.all():
    gaps = grid[~B]; print('  unblocked β (first/last):', np.round(gaps[:5], 2).tolist(), np.round(gaps[-5:], 2).tolist(), flush=True)
