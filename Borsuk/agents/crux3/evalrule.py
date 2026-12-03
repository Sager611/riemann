#!/usr/bin/env python3
"""evalrule.py (agent crux3): set-dependent rules on one set X (exact JSON with 'points', or .npy floats): pole fans P± (ub38; contacts =
first four points, contact hyperplane normal n computed from them), CF0₄ = best central simplex fan (min over rotations of the max same-cell
distance; 20,000 Haar rotations then Nelder–Mead from the best 5), and the union-bound quantities E_T, P_good(T) (20,000 Haar rotations).
Margin of a rule on X = 1 − (max same-cell distance).  Usage: evalrule.py T1,T2 FILE..."""
import sys, json, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
from scipy.linalg import expm
Ts = [float(t) for t in sys.argv[1].split(',')]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
import os
rng = np.random.default_rng(12345); NH = int(os.environ.get('NHAAR', '20000')); FLOOR0 = float(os.environ.get('FLOOR', '0.8'))
M = rng.normal(size=(NH, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H).astype(np.float32)
Tt = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
for fn in sys.argv[2:]:
    if fn.endswith('.npy'): X = np.load(fn)[:, :4]
    else:
        J = json.load(open(fn))
        if 'points_float' in J: X = np.array(J['points_float'])
        elif 'SCALE' in J: S = Fr(J['SCALE']); X = np.array([[float(Fr(c)) for c in p] for p in J.get('contacts', [])] + [[float(Fr(c) / S) for c in p] for p in J['points']])
        else: X = np.array([[float(Fr(c)) for c in p] for p in J['points']])
    P = X[:4]; n_ = len(X); D2 = ((X[:, None] - X[None]) ** 2).sum(-1)
    # contact hyperplane normal and pole fans (frame: n, and the contacts' 3-space)
    u, s, vt = np.linalg.svd(P); n = vt[-1]; n = n if n[3] >= 0 else -n
    Bm = vt[:3]; Pc = P @ Bm.T; Ph = Pc / np.linalg.norm(Pc, axis=1, keepdims=True)
    U_, S_, Vt_ = np.linalg.svd(Ph.T @ Tt); Ga = U_ @ Vt_
    if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt_
    t3 = (Ga @ Tt.T).T; t4 = t3 @ Bm
    def pole(sg): return np.vstack([sg * n, np.sqrt(15) / 4 * t4 - sg / 4 * n])
    def val(V):
        cl = np.argmax(X @ V.T, 1); same = cl[:, None] == cl[None]; return float(np.sqrt((D2 * same).max()))
    CL = np.argmax(np.einsum('pd,nkd->pnk', X.astype(np.float32), DIRS), 2)
    out = {'file': fn.split('/')[-1], 'n': n_, 'pole_plus': round(val(pole(1)), 4), 'pole_minus': round(val(pole(-1)), 4)}
    # best central fan (only pairs above FLOOR matter when the answer exceeds FLOOR)
    for FLOOR in (FLOOR0, 0.0):              # pairs below FLOOR cannot matter if the answer is above FLOOR; else recompute exactly
        PI, PJ = np.nonzero(np.triu(D2 >= FLOOR * FLOOR, 1)); PD = D2[PI, PJ]; vals = np.zeros(NH)
        for s0 in range(0, NH, 100):
            same = CL[PI, s0:s0 + 100] == CL[PJ, s0:s0 + 100]
            vals[s0:s0 + 100] = np.where(same, PD[:, None], 0).max(0) if len(PI) else 0
        if np.sqrt(vals.min()) >= FLOOR: break
    vals = np.sqrt(vals); iu = np.triu_indices(4, 1); bestv = vals.min(); bestV = V5 @ H[int(np.argmin(vals))].T
    for i0 in np.argsort(vals)[:5]:
        def f(w, h0=H[i0]):
            A = np.zeros((4, 4)); A[iu] = w; return val(V5 @ (expm(A - A.T) @ h0).T)
        res = minimize(f, np.zeros(6), method='Nelder-Mead', options={'maxiter': 600, 'xatol': 1e-6, 'fatol': 1e-7})
        if res.fun < bestv:
            A = np.zeros((4, 4)); A[iu] = res.x; bestv = res.fun; bestV = V5 @ (expm(A - A.T) @ H[i0]).T
    out['t_CF'] = round(float(bestv), 4)
    import os
    if os.environ.get('SAVEV'): np.save(os.environ['SAVEV'] + '_' + fn.split('/')[-1].replace('.json', '').replace('.npy', '') + '_V.npy', bestV)
    for T in Ts:
        bad = np.zeros((NH, 5), bool); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1))
        for s0 in range(0, len(I), 4000):
            same = CL[I[s0:s0 + 4000]] == CL[J[s0:s0 + 4000]]
            for k in range(5): bad[:, k] |= np.any(same & (CL[I[s0:s0 + 4000]] == k), 0)
        out['E_%s' % T] = round(float(bad.sum(1).mean()), 3); out['Pgood_%s' % T] = round(float((~bad.any(1)).mean()), 3)
    print(json.dumps(out), flush=True)
