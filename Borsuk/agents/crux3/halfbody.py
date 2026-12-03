#!/usr/bin/env python3
"""halfbody.py (agent crux3): X-free tests at one configuration (default crux4).  (a) pole fan P₊ on the half-body Ω ∩ {x4 ≥ −β}:
max cell diameter (SLSQP-polished from sample pairs).  (b) the cellwise union bound E_free,T(L) = E_Q #{k : diam(L ∩ C_k(Q)) ≥ T} on
the two-anchor lens L = Ω ∩ B(p₊,1) ∩ B(p₋,1) ∩ {x4(p₋) ≤ x4 ≤ x4(p₊)} (sample-based diameters: a LOWER estimate).
Usage: halfbody.py BODY.json MODE ARGS   MODE a: β-list;  MODE b: T p+ (4 comma) p- (4 comma) NROT"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
B = json.load(open(sys.argv[1])); P = np.array(B['P'], float); r = float(np.mean((P ** 2).sum(1))); rng = np.random.default_rng(1)
Tt = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True); U_, S_, Vt_ = np.linalg.svd(Ph.T @ Tt); Ga = U_ @ Vt_
if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt_
t = (Ga @ Tt.T).T; n = np.array([0, 0, 0, 1.0])
def pole(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
def body_sample(balls, slabs, N):
    Z = rng.normal(size=(400000, 4)) * 0.4; ok = np.ones(len(Z), bool)
    for c, rr in balls: ok &= ((Z - c) ** 2).sum(1) <= rr
    for lo, hi in slabs: ok &= (Z[:, 3] >= lo) & (Z[:, 3] <= hi)
    Zi = Z[ok]; c0 = Zi.mean(0); D = rng.normal(size=(N, 4)); D /= np.linalg.norm(D, axis=1, keepdims=True); tmax = np.full(N, np.inf)
    for c, rr in balls:
        w = c0 - c; b = D @ w; disc = b * b - (w @ w - rr); tmax = np.minimum(tmax, -b + np.sqrt(np.maximum(disc, 0)))
    for lo, hi in slabs:
        dn = D[:, 3]; pos = dn > 1e-12; neg = dn < -1e-12
        tmax[pos] = np.minimum(tmax[pos], (hi - c0[3]) / dn[pos]); tmax[neg] = np.minimum(tmax[neg], (lo - c0[3]) / dn[neg])
    return np.vstack([c0 + D * tmax[:, None] * (1 - 1e-9), Zi[:N // 4]])
def celldiam(S, V, balls, slabs, polish=True, starts=6):
    cl = np.argmax(S @ V.T, 1); out = []
    for k in range(5):
        Y = S[cl == k]
        if len(Y) < 2: out.append(0.0); continue
        Dm = ((Y[:, None] - Y[None]) ** 2).sum(-1); best = float(np.sqrt(Dm.max()))
        if polish:
            idx = np.dstack(np.unravel_index(np.argsort(-Dm, axis=None)[:2 * starts:2], Dm.shape))[0]
            cons = []
            for o in (0, 4):
                for c, rr in balls: cons.append({'type': 'ineq', 'fun': (lambda z, o=o, c=c, rr=rr: rr - ((z[o:o + 4] - c) ** 2).sum())})
                for lo, hi in slabs:
                    cons.append({'type': 'ineq', 'fun': (lambda z, o=o, hi=hi: hi - z[o + 3])}); cons.append({'type': 'ineq', 'fun': (lambda z, o=o, lo=lo: z[o + 3] - lo)})
                for j in range(5):
                    if j != k: cons.append({'type': 'ineq', 'fun': (lambda z, o=o, j=j: z[o:o + 4] @ (V[k] - V[j]))})
            for i1, i2 in idx:
                res = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), np.r_[Y[i1], Y[i2]], constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
                z = res.x
                if min(c['fun'](z) for c in cons) > -1e-9: best = max(best, float(np.sqrt(((z[:4] - z[4:]) ** 2).sum())))
        out.append(round(best, 4))
    return out
balls0 = [(np.zeros(4), r)] + [(p, 1.0) for p in P]
if sys.argv[2] == 'a':
    for beta in [float(b) for b in sys.argv[3].split(',')]:
        sl = [(-beta, 1.0)]; S = body_sample(balls0, sl, 3000)
        print(json.dumps({'r': round(r, 4), 'beta': beta, 'P_plus_cells': celldiam(S, pole(1), balls0, sl)}), flush=True)
else:
    T = float(sys.argv[3]); pp = np.array([float(v) for v in sys.argv[4].split(',')]); pm = np.array([float(v) for v in sys.argv[5].split(',')]); NR = int(sys.argv[6])
    balls = balls0 + [(pp, 1.0), (pm, 1.0)]; sl = [(pm[3], pp[3])]; S = body_sample(balls, sl, 3000)
    s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
    M = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
    cnt = []
    for h in H:
        ds = celldiam(S, V5 @ h.T, balls, sl, polish=False); cnt.append(sum(d >= T for d in ds))
    print(json.dumps({'T': T, 'p_plus': pp.tolist(), 'p_minus': pm.tolist(), 'lens_sample': len(S), 'E_free_lower': round(float(np.mean(cnt)), 3),
                      'P_all_cells_below_T': round(float(np.mean(np.array(cnt) == 0)), 3), 'pole_plus_cells': celldiam(S, pole(1), balls, sl)}), flush=True)
