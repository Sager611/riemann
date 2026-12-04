#!/usr/bin/env python3
r"""jung8: H* coverage with 2-vertex replacements: V' = (V \ {v_k, v_l}) ∪ {c, c'}, c, c' on the 2-sphere of points at
distance 1 from V \ {v_k, v_l}, |c - c'| = 1; apex a = the completion of V' on either side.  Maximise
F = min(1 - max|x - c|, 1 - max|x - c'|, sigma0 + min_{|x-a|>1} height_{V',a}(x)) over the 3-dim family (Nelder-Mead,
restarts) for the X's that arc completions (hstar.py) leave uncovered.  Usage: hstar3.py trials extra seed"""
import sys, json, numpy as np
from scipy.optimize import minimize
exec(open(__file__.rsplit('/', 1)[0] + '/hstar.py').read().split('res = {')[0])   # reuse frame, sampler, covered()
rng2 = np.random.default_rng(int(sys.argv[3]) + 100)
def sphere_frame(k, l):
    idx = [i for i in range(8) if i not in (k, l)]
    P6 = Vr[idx]; cen = P6.mean(0)
    # orthonormal basis of the orthogonal complement of aff(P6) (3-dim)
    D = (P6[1:] - P6[0]).T                     # 8 x 5
    Qf, _ = np.linalg.qr(np.c_[D, np.eye(8)])
    comp = Qf[:, 5:8]                          # 3 orthonormal directions orthogonal to aff P6
    rad = np.sqrt(1 - np.linalg.norm(P6[0] - cen) ** 2)
    return P6, cen, comp, rad
def completion_value(X, k, l, z):
    P6, cen, comp, rad = sphere_frame(k, l)
    th, ph, psi = z
    u = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
    # second point at chord 1: rotate u by angle th0 within the plane spanned by u and w (w ⟂ u, parametrised by psi)
    a1 = np.array([1.0, 0, 0]) if abs(u[0]) < 0.9 else np.array([0, 1.0, 0])
    w1 = a1 - (a1 @ u) * u; w1 /= np.linalg.norm(w1); w2 = np.cross(u, w1)
    w = np.cos(psi) * w1 + np.sin(psi) * w2
    u2 = np.cos(th0) * u + np.sin(th0) * w
    c1 = cen + rad * comp @ u; c2 = cen + rad * comp @ u2
    best = -9
    for apex_dir in (1, -1):
        Vp = np.vstack([P6, c1, c2]); g = Vp.mean(0)
        # apex: g ± (3/4) n, n unit normal of aff(Vp)
        Dm = (Vp[1:] - Vp[0]).T; Qn, _ = np.linalg.qr(np.c_[Dm, np.eye(8)]); n = Qn[:, 7]
        a = g + apex_dir * 0.75 * n
        if abs(np.linalg.norm(a - Vp[0]) - 1) > 1e-9: continue
        f1 = 1 - np.max(np.linalg.norm(X - c1, axis=1)); f2 = 1 - np.max(np.linalg.norm(X - c2, axis=1))
        far = np.linalg.norm(X - a, axis=1) > 1
        f3 = SIG + (np.min((X[far] - g) @ (apex_dir * n)) if far.any() else 9)
        best = max(best, min(f1, f2, f3))
    return best
res = {'trials': 0, 'arc_covered': 0, 'pair_covered': 0}
for t in range(T):
    X = two_sided_X()
    if X is None: continue
    res['trials'] += 1
    if covered(X): res['arc_covered'] += 1; continue
    Xall = np.vstack([Vr, X]); found = False
    for k in range(8):
        for l in range(k + 1, 8):
            for rs in range(6):
                z0 = rng2.uniform([0, 0, 0], [np.pi, 2 * np.pi, 2 * np.pi])
                r = minimize(lambda z: -completion_value(Xall, k, l, z), z0, method='Nelder-Mead', options={'maxiter': 400, 'xatol': 1e-6, 'fatol': 1e-9})
                if -r.fun >= 0: found = True; break
            if found: break
        if found: break
    res['pair_covered'] += found
print(json.dumps(res))
