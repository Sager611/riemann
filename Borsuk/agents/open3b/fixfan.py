"""fixfan.py - FIXED contact-dependent central fans on the lower Open3 row (open3b pilot): for equilateral contacts at r, sample the shell
of Ω(r) = B(0, √r) ∩ ⋂ B(p_k, 1) where unit pairs inside one cell can live (|x| >= s_min), and search frames Q minimising
A(Q) = max over cells of the largest pair distance <= 1 among sampled points of the cell (a fixed fan splits every admissible set at r with
margin < 1 iff no cell ∩ Ω(r) holds a pair at distance in [T, 1]).  Random search + local refinement.  Usage: fixfan.py r NPTS NREST NSTEP"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
r, NPTS, NREST, NSTEP = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(5)
s = np.sqrt(r); ph = np.radians([90, 210, 330]); PH = np.c_[np.cos(ph), np.sin(ph), np.zeros(3), np.zeros(3)]; P = s * PH
smin = (-(4 / 3) * s + np.sqrt((16 / 9) * s * s - 4 * (s * s - 1))) / 2          # partner radius of a sphere point at angle arccos(-2/3)
X = []
while len(X) < NPTS:
    U = rng.normal(size=(4 * NPTS, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); rad = rng.uniform(smin, s, size=(4 * NPTS, 1)) ** 1.0
    Y = U * rad; ok = np.all(((Y[:, None] - P[None]) ** 2).sum(-1) <= 1, 1); X.extend(Y[ok][: NPTS - len(X)])
X = np.array(X); Xh = X / np.linalg.norm(X, axis=1, keepdims=True)
print(f'r = {r}: shell radii [{smin:.4f}, {s:.4f}], {len(X)} points', flush=True)
def score(V, full=False, cap1=True):
    G = Xh @ V.T; cell = np.argmax(G, 1); worst = 0.0
    for k in range(5):
        Z = X[cell == k]
        if len(Z) < 2: continue
        n2 = (Z * Z).sum(1)
        for a in range(0, len(Z), 500):
            D2 = n2[a:a + 500, None] + n2[None] - 2 * (Z[a:a + 500] @ Z.T); D2[D2 > 1] = (0 if cap1 else D2[D2 > 1]); worst = max(worst, float(np.sqrt(max(D2.max(), 0))))
    return worst
V0 = frame(0.0, 0.0)
def haar():
    A = rng.normal(size=(4, 4)); Qm, Rm = np.linalg.qr(A); return Qm * np.sign(np.diag(Rm))
from scipy.linalg import expm
best = (9, None)
for rr in range(NREST):
    Q = haar(); sc = score(V0 @ Q.T); step = 0.15
    for t in range(NSTEP):
        A = rng.normal(size=(4, 4)) * step; Q2 = expm(A - A.T) @ Q; s2 = score(V0 @ Q2.T)
        if s2 < sc: Q, sc = Q2, s2
        elif t % 30 == 29: step *= 0.7
    if sc < best[0]: best = (sc, Q)
    print(f'  restart {rr}: A = {sc:.5f} (best {best[0]:.5f})', flush=True)
Qb = best[1]; print('best frame: full sampled cell diameters (no cap at 1):', round(score(V0 @ Qb.T, cap1=False), 5), flush=True)
print('random frames (full sampled max diameter):', [round(score(V0 @ haar().T, cap1=False), 4) for _ in range(5)], flush=True)
# symmetric family check
bs = min((score(frame(a, np.radians(b))), a, b) for a in range(0, 120, 10) for b in range(0, 360, 15))
print(f'best symmetric frame(α, β) on a 10°×15° grid: A = {bs[0]:.5f} at α = {bs[1]}, β = {bs[2]}', flush=True)
np.save(f'Borsuk/agents/open3b/out/fixfan_r{r}_bestQ.npy', best[1])
