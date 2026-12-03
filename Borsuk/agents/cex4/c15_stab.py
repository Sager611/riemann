#!/usr/bin/env python3
"""cex4: how far below r = 1/3 does the C15*-type blocker of NC(β) survive?  3-fold (Π-rotation) symmetric perturbed C15*: contacts,
poles y_i = R b̂_i, crowns c_ik = y_i − u_ik (u_ik = −a p̂_k + sqrt(1−a²) b̂_i), pole partners z_i± = y_i − w_i± with w_i± = Rot(120° i) w_±,
w_± = unit vectors in the lens of y_0 parametrised by (polar angle from b̂_0, azimuth) — 4 parameters.  Objective: maximise
min_β max_i depth_i(β) (pole cells {ŷ_i, u_i1..3, w_i+, w_i−}) subject to admissibility (all distances <= 1, |x| <= R).  Nelder-Mead
restarts on the non-smooth objective (infeasible = −100).  Usage: c15_stab.py r NSTART SEED"""
import sys, itertools, numpy as np
from scipy.optimize import minimize
r_, NST, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(SEED); R = np.sqrt(r_)
EPS = np.degrees(np.arccos(np.sqrt(5 / 6))); CAP = 65.9
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]; CT = R * PH
B = [np.array([0, 0, np.cos(np.radians(120 * i)), np.sin(np.radians(120 * i))]) for i in range(3)]
def rotPi(v, deg):
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg)); w = v.copy(); w[2], w[3] = c * v[2] - s * v[3], s * v[2] + c * v[3]; return w
a = min(0.5, np.sqrt(max(0.0, 1 - 1 / (4 * r_)))); thL = np.degrees(np.arccos(min(1.0, 1 / (2 * R))))
U = {(i, k): -a * PH[k] + np.sqrt(1 - a * a) * B[i] for i in range(3) for k in range(3)}
def frame(be):
    t3 = np.deg2rad(90 + 120 * np.arange(3)); c = np.array([np.cos(be), np.sin(be)]) / np.sqrt(6); e = np.array([-np.sin(be), np.cos(be)])
    V5 = np.zeros((5, 4)); V5[:3, :2] = np.sqrt(5 / 6) * np.c_[np.cos(t3), np.sin(t3)]; V5[:3, 2:] = c
    V5[3, 2:] = -1.5 * c + np.sqrt(2.5) / 2 * e; V5[4, 2:] = -1.5 * c - np.sqrt(2.5) / 2 * e
    return V5
SUBS = [S for k in range(1, 5) for S in itertools.combinations(range(4), k)]
def pn(V5, k, Uu):
    G = -np.delete(V5, k, 0); best = np.zeros(len(Uu)); done = (Uu @ G.T <= 1e-14).all(1)
    for S in SUBS:
        GS = G[list(S)]; lam = Uu @ np.linalg.solve(GS @ GS.T, GS).T; Pr = lam @ GS; Rr = Uu - Pr
        oth = [j for j in range(4) if j not in S]; ok = (lam >= -1e-12).all(1) & ~done
        if oth: ok &= (Rr @ G[oth].T <= 1e-10).all(1)
        best[ok] = np.linalg.norm(Pr[ok], axis=1); done |= ok
    return best
STEP = float(__import__('os').environ.get('BSTEP', '2.0'))
FR = [frame(b) for b in np.radians(np.arange(0, 120, STEP))]   # 3-fold symmetry: β in [0, 120) suffices
# lens frame at pole 0: radial b̂_0, in-Π tangent t0, and W directions e1, e2
t0 = np.array([0, 0, -np.sin(0.0), np.cos(0.0)]); e1 = np.array([1.0, 0, 0, 0]); e2 = np.array([0, 1.0, 0, 0])
def wvec(pol, az):
    tang = np.cos(az) * t0 + np.sin(az) * (np.cos(0.0) * e1 + 0 * e2)
    return np.cos(pol) * B[0] + np.sin(pol) * tang
def build(p):
    w_p = wvec(p[0], p[1]); w_m = wvec(p[2], p[3])
    pts = list(CT) + [R * b for b in B] + [R * B[i] - U[(i, k)] for i in range(3) for k in range(3)]
    Wc = []
    for i in range(3):
        wp, wm = rotPi(w_p, 120 * i), rotPi(w_m, 120 * i); pts += [R * B[i] - wp, R * B[i] - wm]
        Wc.append(np.array([B[i]] + [U[(i, k)] for k in range(3)] + [wp, wm]))
    return np.array(pts), Wc
def score(p):
    X, Wc = build(p); D2 = ((X[:, None] - X[None]) ** 2).sum(2)
    viol = max(D2.max() - 1, ((X * X).sum(1) - r_).max())
    if viol > 1e-12: return -100 - 1e3 * viol
    best = 1e9
    for V5 in FR:
        dmax = -1e9
        for W in Wc:
            sl = np.stack([EPS - np.degrees(np.arccos(np.clip(pn(V5, k, W), -1, 1))) for k in range(5)], 1)
            sl[:, :3] = np.maximum(sl[:, :3], CAP - np.degrees(np.arccos(np.clip(W @ PH.T, -1, 1))))
            dmax = max(dmax, (-sl).max(0).min())
        best = min(best, dmax)
    return best
# targets: (y_0 − y_1) and (y_0 − y_2) directions: polar 30° from b̂_0 toward ∓ tangent
tg = [np.radians(min(30, thL)), 0.0, np.radians(min(30, thL)), np.pi]
bestv = (-1e9, None)
for st in range(NST):
    x0 = np.array(tg) + (rng.normal(size=4) * np.radians([1, 3, 1, 3]) if st else 0)
    x0[0] = min(x0[0], np.radians(thL)); x0[2] = min(x0[2], np.radians(thL))
    res = minimize(lambda p: -score(p), x0, method='Nelder-Mead', options={'maxiter': 300, 'xatol': 1e-6, 'fatol': 1e-6})
    v = -res.fun
    if v > bestv[0]: bestv = (v, res.x)
    print('start %d: min_β max_i depth = %.4f deg  params(deg) %s' % (st, v, np.round(np.degrees(res.x), 3)), flush=True)
print('BEST r %.5f : %.4f deg  (lens radius %.3f deg)' % (r_, bestv[0], thL))
np.save('Borsuk/agents/cex4/out/c15_stab_%s.npy' % r_, build(bestv[1])[0])
