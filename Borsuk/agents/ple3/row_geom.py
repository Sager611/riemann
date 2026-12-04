"""row_geom.py - row analogue of U2/BSEP (NUMERICAL). For a contact triangle (r, A, B) [contacts at angles 90, 90+A, 90+A+B,
radius sqrt r], patch points x=(u,b) with |b| >= beta in Omega_3(r): find the minimal b-angle between two points at distance >= T,
for (all pairs | same closed W-Voronoi cell | different cells).  Inner problem in closed form: for fixed u_x, u_y the extremal
|b| are endpoints of [beta, smax(u)].  Grid over u (vectorised) + Nelder-Mead polish.
usage: row_geom.py r A B [beta] [T2] [h]"""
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
    u = np.atleast_2d(u)
    v = r - (u ** 2).sum(1)
    for p in P: v = np.minimum(v, 1 - ((u - p) ** 2).sum(1))
    return v
def cell(u, tol=1e-9):
    d = ((u[:, None, :] - P[None, :, :]) ** 2).sum(2)
    m = d.min(1, keepdims=True)
    return d <= m + tol      # boolean (n,3): closed cells
g = np.arange(-R, R + h, h)
U = np.array([(a, b) for a in g for b in g])
S2 = smax2(U); keep = S2 >= beta ** 2
U = U[keep]; S = np.sqrt(S2[keep]); C = cell(U)
n = len(U)
def hval(ux, uy, sx, sy):
    D = ((ux - uy) ** 2).sum(-1)
    best = None
    for s in (beta, sx):
        for t in (beta, sy):
            s = np.broadcast_to(s, D.shape) if np.ndim(s) else s
            v = (D + s ** 2 + t ** 2 - T2) / (2 * s * t)
            best = v if best is None else np.maximum(best, v)
    return best
res = {}
for mode in ('all', 'same', 'diff'):
    bestv = -9; arg = None
    for i0 in range(0, n, 400):
        ux = U[i0:i0 + 400, None, :]; sx = S[i0:i0 + 400, None]
        hv = hval(ux, U[None, :, :], sx, S[None, :])
        same = (C[i0:i0 + 400, None, :] & C[None, :, :]).any(2)
        if mode == 'same': hv = np.where(same, hv, -9)
        if mode == 'diff': hv = np.where(~(C[i0:i0+400, None, :] == C[None, :, :]).all(2) & ~same, hv, -9)
        j = np.unravel_index(np.argmax(hv), hv.shape)
        if hv[j] > bestv: bestv = hv[j]; arg = (i0 + j[0], j[1])
    res[mode] = (bestv, arg)
def polish(i, j, mode):
    ci = np.argmax(~C[i]) if False else None
    def f(z):
        ux, uy = z[:2], z[2:]
        sx2, sy2 = smax2(ux)[0], smax2(uy)[0]
        if sx2 < beta ** 2 or sy2 < beta ** 2: return 10 + max(0, beta**2 - sx2) + max(0, beta**2 - sy2)
        cx, cy = cell(ux[None])[0], cell(uy[None])[0]
        if mode == 'same' and not (cx & cy).any(): return 5
        if mode == 'diff' and (cx & cy).any(): return 5
        return -float(hval(ux, uy, math.sqrt(sx2), math.sqrt(sy2)))
    z0 = np.concatenate([U[i], U[j]])
    o = minimize(f, z0, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-12, 'maxiter': 4000})
    return -o.fun, o.x
print(f'r={r} A={A} B={B} C={360-A-B:.3f} beta={beta} T2={T2} grid n={n}')
for mode, (v, (i, j)) in res.items():
    pv, z = polish(i, j, mode)
    v = max(v, pv)
    ang = 0.0 if v >= 1 else math.degrees(math.acos(max(-1, v)))
    ux, uy = z[:2], z[2:]
    print(f'{mode:4s}: min b-angle {ang:8.3f} deg (cos {v:.5f})  ux=({ux[0]:+.4f},{ux[1]:+.4f}) |ux|={np.hypot(*ux):.4f} cell {np.where(cell(ux[None])[0])[0].tolist()} smax {math.sqrt(max(0,smax2(ux)[0])):.4f}'
          f' | uy=({uy[0]:+.4f},{uy[1]:+.4f}) |uy|={np.hypot(*uy):.4f} cell {np.where(cell(uy[None])[0])[0].tolist()} smax {math.sqrt(max(0,smax2(uy)[0])):.4f}')
