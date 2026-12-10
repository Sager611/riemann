#!/usr/bin/env python3
"""cex4: odd-cycle generalisation of open3b's CAP60 blocker for r <= 1/3.  Find an admissible configuration: contacts (equilateral,
circumradius sqrt r), poles y_0..y_{m-1} whose diametral pairs (y_i, y_{i+s}) (s = (m-1)/2, a star polygon) form an ODD cycle, and for each
pole i and contact k a crown c_ik = y_i + v_ik (|v_ik| = 1, so (y_i, c_ik) is diametral and -v_ik ∈ N(y_i)), all pairwise distances <= 1,
all points in B(0, sqrt r), minimising t = max_{i,k} angle(v_ik, p^_k).  Lemma (CAP-odd, same proof as CAP60): if O_k ⊇ cap°(p^_k, rho)
with rho > t (k = 1,2,3) and all O_k open antipodal-free, no crux body containing the configuration fits — each pole's cell contains
-v_ik whose antipode v_ik lies in O_k, so poles avoid O_1..O_3, and an odd cycle of mutually diametral poles cannot be 2-coloured by
O_4, O_5.  SLSQP multistart.  Usage: odd_cap.py r M NSTART SEED"""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, numpy as np
from scipy.optimize import minimize
r_, M, NST, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(SEED)
R = np.sqrt(r_); th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]; CT = R * PH
s = (M - 1) // 2; cyc = [(i, (i + s) % M) for i in range(M)]
NV = 4 * M + 4 * 3 * M + 1
def unpack(z):
    Y = z[:4 * M].reshape(M, 4); V = z[4 * M:4 * M + 12 * M].reshape(M, 3, 4); return Y, V, z[-1]
def pts(z):
    Y, V, t = unpack(z); Vn = V / np.linalg.norm(V, axis=2, keepdims=True); C = (Y[:, None, :] + Vn).reshape(-1, 4)
    return Y, Vn, C
iu = None
def cons_ineq(z):
    Y, Vn, C = pts(z); t = z[-1]
    P = np.vstack([CT, Y, C]); n = len(P)
    D = ((P[:, None] - P[None]) ** 2).sum(2); a, b = np.triu_indices(n, 1)
    out = [1 + 1e-9 - D[a, b]]                              # all distances <= 1
    out.append(r_ - (Y * Y).sum(1)); out.append(r_ - (C * C).sum(1))
    cosang = np.einsum('ikd,kd->ik', Vn, PH); out.append((cosang - np.cos(t)).ravel())
    return np.concatenate(out)
def cons_eq(z):
    Y, _, _ = pts(z); return np.array([((Y[i] - Y[j]) ** 2).sum() - 1 for i, j in cyc] + [((z[4*M:4*M+12*M].reshape(M,3,4)) ** 2).sum(2).ravel()[0] * 0])
best = (999.0, None)
for st in range(NST):
    rho = 1 / (2 * np.sin(np.pi * s / M)); ang0 = rng.uniform(0, 2 * np.pi)
    Y0 = np.array([[0, 0, rho * np.cos(ang0 + 2 * np.pi * i / M), rho * np.sin(ang0 + 2 * np.pi * i / M)] for i in range(M)]) + 0.05 * rng.normal(size=(M, 4))
    V0 = np.zeros((M, 3, 4))
    for i in range(M):
        bh = Y0[i, 2:] / np.linalg.norm(Y0[i, 2:])
        for k in range(3): V0[i, k, :2] = 0.42 * PH[k, :2]; V0[i, k, 2:] = -0.9 * bh
    V0 += 0.05 * rng.normal(size=V0.shape)
    z0 = np.concatenate([Y0.ravel(), V0.ravel(), [np.radians(70)]])
    res = minimize(lambda z: z[-1], z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons_ineq}, {'type': 'eq', 'fun': lambda z: np.array([((pts(z)[0][i] - pts(z)[0][j]) ** 2).sum() - 1 for i, j in cyc])}],
                   options={'maxiter': 800, 'ftol': 1e-12})
    viol = max(0, -cons_ineq(res.x).min()); eqv = np.abs(np.array([((pts(res.x)[0][i] - pts(res.x)[0][j]) ** 2).sum() - 1 for i, j in cyc])).max()
    tdeg = np.degrees(res.x[-1])
    if viol < 1e-7 and eqv < 1e-7 and tdeg < best[0]: best = (tdeg, res.x)
    print('start %d: t = %.3f deg  ineq-viol %.1e  eq-viol %.1e  success %s' % (st, tdeg, viol, eqv, res.success), flush=True)
if best[1] is not None:
    np.save((_paths_os.path.join(_paths_tmp(), 'odd_cap_%s_%d.npy')) % (r_, M), best[1]); Y, Vn, C = pts(best[1])
    print('BEST r %.4f M %d: t = %.4f deg ; pole norms %s' % (r_, M, best[0], np.round(np.linalg.norm(Y, axis=1), 4)))
else: print('no feasible start')
