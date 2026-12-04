"""row_q.py - (NUMERICAL) conflict-capable region Q on the row: x=(u,s=|b|) is conflict-capable iff some point y in a common
closed W-Voronoi cell (any |b_y| <= smax) is T-far from it; threshold s_Q(u).  Then the min b-angle among T-far pairs of
conflict-capable patch points (all / same cell / different cells).  usage: row_q.py r A B [beta] [T2] [h]"""
import sys, math
import numpy as np
from scipy.optimize import minimize
r = float(sys.argv[1]); A = float(sys.argv[2]); B = float(sys.argv[3])
beta = float(sys.argv[4]) if len(sys.argv) > 4 else 0.25
T2 = float(sys.argv[5]) if len(sys.argv) > 5 else 0.998001
h = float(sys.argv[6]) if len(sys.argv) > 6 else 0.012
R = math.sqrt(r)
angs = np.radians([90, 90 + A, 90 + A + B])
P = np.stack([R * np.cos(angs), R * np.sin(angs)], 1)
def smax2(u):
    u = np.atleast_2d(u); v = r - (u ** 2).sum(1)
    for p in P: v = np.minimum(v, 1 - ((u - p) ** 2).sum(1))
    return v
def cell(u, tol=1e-9):
    u = np.atleast_2d(u); d = ((u[:, None, :] - P[None, :, :]) ** 2).sum(2)
    return d <= d.min(1, keepdims=True) + tol
g = np.arange(-R, R + h, h)
U = np.array([(a, b) for a in g for b in g]); S2 = smax2(U); k = S2 >= 0
U = U[k]; S = np.sqrt(S2[k]); C = cell(U); n = len(U)
# s_Q(u): min over same-cell u_y of sqrt(T2 - |u-u_y|^2) - smax(u_y)
sQ = np.full(n, np.inf)
for i0 in range(0, n, 500):
    D = ((U[i0:i0+500, None, :] - U[None, :, :]) ** 2).sum(2)
    same = (C[i0:i0+500, None, :] & C[None, :, :]).any(2)
    val = np.sqrt(np.maximum(T2 - D, 0)) - S[None, :]
    val = np.where(same, val, np.inf)
    sQ[i0:i0+500] = val.min(1)
lo = np.maximum(beta, sQ); ok = lo <= S
print(f'r={r} A={A} B={B} C={360-A-B:.2f} beta={beta} T2={T2}: grid {n}, conflict-capable patch grid points {ok.sum()}')
print(f'  min s_Q over grid {sQ.min():.4f} at u={U[np.argmin(sQ)]}, (max smax {S.max():.4f})')
Uq, Sq, Lq, Cq = U[ok], S[ok], lo[ok], C[ok]; m = len(Uq)
def hval(D, lx, sx, ly, sy):
    best = None
    for s in (lx, sx):
        for t in (ly, sy):
            v = (D + s ** 2 + t ** 2 - T2) / (2 * s * t)
            best = v if best is None else np.maximum(best, v)
    return best
for mode in ('all', 'same', 'diff'):
    bestv, arg = -9, None
    for i0 in range(0, m, 400):
        D = ((Uq[i0:i0+400, None, :] - Uq[None, :, :]) ** 2).sum(2)
        hv = hval(D, Lq[i0:i0+400, None], Sq[i0:i0+400, None], Lq[None, :], Sq[None, :])
        same = (Cq[i0:i0+400, None, :] & Cq[None, :, :]).any(2)
        if mode == 'same': hv = np.where(same, hv, -9)
        if mode == 'diff': hv = np.where(~same, hv, -9)
        j = np.unravel_index(np.argmax(hv), hv.shape)
        if hv[j] > bestv: bestv, arg = hv[j], (i0 + j[0], j[1])
    i, j = arg
    ang = 0.0 if bestv >= 1 else math.degrees(math.acos(max(-1, bestv)))
    print(f'  {mode:4s}: min b-angle {ang:7.2f}  x: u={Uq[i].round(3)} |u|={np.hypot(*Uq[i]):.3f} cells {np.where(Cq[i])[0].tolist()} s in [{Lq[i]:.3f},{Sq[i]:.3f}]'
          f' | y: u={Uq[j].round(3)} |u|={np.hypot(*Uq[j]):.3f} cells {np.where(Cq[j])[0].tolist()} s in [{Lq[j]:.3f},{Sq[j]:.3f}]')
