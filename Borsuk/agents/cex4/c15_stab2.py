#!/usr/bin/env python3
"""cex4 P-STAB2: is r0 ≈ 0.331 (lowest r where perturbed-C15* configurations block NC(β) for every β) a property of the 4-parameter
3-fold symmetric family of c15_stab.py?  Richer family, no symmetry: pole i at y_i = R ŷ_i, ŷ_i = cos τ_i Rot_Π(120 i + δ_i) b̂_0 +
sin τ_i (cos ψ_i e1 + sin ψ_i e2); crowns c_ik = y_i − u_ik, u_ik = cos ρ ŷ_i + sin ρ d_ik (d_ik = unit tangent toward −p̂_k, ρ = lens
radius arccos(1/(2R)): c_ik on the sphere, |y_i − c_ik| = 1); NP partners per pole z = y_i − w, w = cos(pol) ŷ_i + sin(pol) d(az1, az2)
(d in the tangent frame t1 = in-Π tangent, t2, t3).  Objective: min over β (full circle, BSTEP grid) of max_i depth_i(β) (pole cells
{ŷ_i, u_i0..2, w_i·}), infeasible = −100 − 1e3·violation.  Stage 1: symmetric 4-parameter optimum (as c15_stab.py); stage 2: full family
from it (Nelder-Mead adaptive + perturbed restarts).  Usage: c15_stab2.py r NP NREST SEED [INIT.npy]"""
import sys, os, itertools, time, numpy as np
from scipy.optimize import minimize
r_, NP, NREST, SEED = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(SEED)
INIT = sys.argv[5] if len(sys.argv) > 5 else None
R = np.sqrt(r_); RHO = np.arccos(min(1.0, 1 / (2 * R))); EPS = np.degrees(np.arccos(np.sqrt(5 / 6))); CAP = 65.9
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]; CT = R * PH
e1 = np.array([1.0, 0, 0, 0]); e2 = np.array([0, 1.0, 0, 0])
def pib(deg): t = np.radians(deg); return np.array([0, 0, np.cos(t), np.sin(t)])
STEP = float(os.environ.get('BSTEP', '2.0')); BETAS = np.radians(np.arange(0, 360, STEP))
def frame(be):
    t3 = np.deg2rad(90 + 120 * np.arange(3)); c = np.array([np.cos(be), np.sin(be)]) / np.sqrt(6); e = np.array([-np.sin(be), np.cos(be)])
    V5 = np.zeros((5, 4)); V5[:3, :2] = np.sqrt(5 / 6) * np.c_[np.cos(t3), np.sin(t3)]; V5[:3, 2:] = c
    V5[3, 2:] = -1.5 * c + np.sqrt(2.5) / 2 * e; V5[4, 2:] = -1.5 * c - np.sqrt(2.5) / 2 * e
    return V5
# precompute projection data for all (β, k, S)
FR = np.array([frame(b) for b in BETAS])                       # (nb, 5, 4)
GEN = np.array([[np.delete(-FR[b], k, 0) for k in range(5)] for b in range(len(BETAS))])   # (nb, 5, 4, 4) generators of T_k
PRE = []
for s in range(1, 5):
    combos = list(itertools.combinations(range(4), s))
    GS = GEN[:, :, combos, :]                                    # (nb, 5, nq, s, 4)
    MS = np.linalg.solve(GS @ np.swapaxes(GS, -1, -2), GS)       # (nb, 5, nq, s, 4)
    oth = [[j for j in range(4) if j not in S] for S in combos]
    GO = GEN[:, :, oth, :] if s < 4 else None                    # (nb, 5, nq, 4 − s, 4)
    PRE.append((GS, MS, GO))
def pnorm_all(Wv):
    """|P_{T_k(β)} u| for all β, k and vertices u (rows of Wv): (nb, 5, nv)."""
    best = np.zeros((len(BETAS), 5, len(Wv)))
    for GS, MS, GO in PRE:
        lam = np.einsum('bkqij,vj->bkqvi', MS, Wv); Pr = np.einsum('bkqvi,bkqij->bkqvj', lam, GS)
        ok = (lam >= -1e-12).all(-1)
        if GO is not None:
            Res = Wv[None, None, None] - Pr; ok &= (np.einsum('bkqoj,bkqvj->bkqvo', GO, Res) <= 1e-10).all(-1)
        nr = np.where(ok, np.linalg.norm(Pr, axis=-1), 0.0); best = np.maximum(best, nr.max(2))
    return best
def tangent_frame(yh):
    pi = yh.copy(); pi[:2] = 0; t1 = np.array([0, 0, -pi[3], pi[2]])
    B = [yh]
    for v in (t1, e1, e2, np.array([0, 0, 1.0, 0]), np.array([0, 0, 0, 1.0])):
        v = v - sum((v @ b) * b for b in B)
        if np.linalg.norm(v) > 1e-8: B.append(v / np.linalg.norm(v))
        if len(B) == 4: break
    return B[1], B[2], B[3]
def unit(v): return v / np.linalg.norm(v)
def build(par):
    """par: 3 pole triples (δ, τ, ψ) [deg] then 3·NP partner triples (pol, az1, az2) [deg]."""
    par = np.radians(par); pts = list(CT); Wc = []
    for i in range(3):
        dl, ta, ps = par[3 * i: 3 * i + 3]
        yh = np.cos(ta) * pib(120 * i + np.degrees(dl)) + np.sin(ta) * (np.cos(ps) * e1 + np.sin(ps) * e2); y = R * yh
        pts.append(y)
        t1, t2, t3 = tangent_frame(yh); verts = [yh]
        for k in range(3):
            dk = -PH[k] - (-PH[k] @ yh) * yh; dk = unit(dk); u = np.cos(RHO) * yh + np.sin(RHO) * dk
            pts.append(y - u); verts.append(u)
        for j in range(NP):
            pol, a1, a2 = par[9 + 3 * (NP * i + j): 9 + 3 * (NP * i + j) + 3]
            d = np.cos(a1) * t1 + np.sin(a1) * (np.cos(a2) * t2 + np.sin(a2) * t3); w = np.cos(pol) * yh + np.sin(pol) * d
            pts.append(y - w); verts.append(w)
        Wc.append(np.array(verts))
    return np.array(pts), Wc
NV = 4 + NP
def score(par, detail=False):
    X, Wc = build(par); D2 = ((X[:, None] - X[None]) ** 2).sum(2)
    viol = max(D2.max() - 1, ((X * X).sum(1) - r_).max())
    if viol > 1e-12: return -100 - 1e3 * viol
    Wv = np.vstack(Wc); pn = pnorm_all(Wv)                       # (nb, 5, nv)
    ang = np.degrees(np.arccos(np.clip(pn, -1, 1))); sl = EPS - ang
    capang = np.degrees(np.arccos(np.clip(Wv @ PH.T, -1, 1)))     # (nv, 3)
    sl[:, :3, :] = np.maximum(sl[:, :3, :], (CAP - capang).T[None])
    dep = (-sl).reshape(len(BETAS), 5, 3, NV).max(3).min(1)       # (nb, 3): depth of pole i at β
    m = dep.max(1)
    if detail: return m.min(), np.degrees(BETAS[np.argmin(m)]), (m > 0).mean()
    return m.min()
def sym_par(p4):
    """symmetric 4-parameter family of c15_stab.py (partners ±, pole i rotated copies) in the full parametrisation."""
    par = [0, 0, 0] * 3
    for i in range(3):
        for j in range(NP):
            if j == 0: par += [p4[0], p4[1], 0]
            elif j == 1: par += [p4[2], p4[3], 0]
            else: par += [5.0, 90.0, 0.0]
    return np.array(par, float)
t0 = time.time(); RHOd = np.degrees(RHO)
# stage 1: symmetric optimum (4 parameters), started from INIT (c15_stab output) or the pole–pole targets
if INIT:
    X0 = np.load(INIT); yh0 = pib(0); p4 = []
    for idx in (15, 16):
        w = R * yh0 - X0[idx]; pol = np.degrees(np.arccos(np.clip(w @ yh0, -1, 1))); t = unit(w - (w @ yh0) * yh0)
        t1_, t2_, _ = tangent_frame(yh0); p4 += [min(pol, RHOd - 0.01), np.degrees(np.arctan2(t @ t2_, t @ t1_))]
else:
    p4 = [float(t) for t in os.environ.get('P4', '25.209,3.002,27.281,175.004').split(',')]
    p4[0] = min(p4[0], RHOd - 0.05); p4[2] = min(p4[2], RHOd - 0.05)
f4 = lambda q: -score(sym_par(q))
best4 = (score(sym_par(p4)), np.array(p4, float))
for st in range(3):
    x0 = best4[1] + (rng.normal(size=4) * [0.5, 2, 0.5, 2] if st else 0)
    res = minimize(f4, x0, method='Nelder-Mead', options={'maxiter': 600, 'xatol': 1e-5, 'fatol': 1e-6})
    if -res.fun > best4[0]: best4 = (-res.fun, res.x)
v4, b4, frac4 = score(sym_par(best4[1]), True)
print('r %.5f NP %d  lens %.3f deg  STAGE1 symmetric: depth %.4f deg (worst β %.1f, blocked %.3f) params %s  [%.0f s]' % (r_, NP, RHOd, v4, b4, frac4, np.round(best4[1], 3), time.time() - t0), flush=True)
# stage 2: full family
best = (v4, sym_par(best4[1]))
scale = np.array([1.0, 1.0, 20.0] * 3 + [0.5, 5.0, 5.0] * (3 * NP))
for st in range(NREST):
    x0 = best[1] + (rng.normal(size=len(best[1])) * scale * (0.3 if st % 2 else 1.0) if st else 0)
    res = minimize(lambda q: -score(q), x0, method='Nelder-Mead', options={'maxiter': int(os.environ.get('MAXFEV', '4000')), 'maxfev': int(os.environ.get('MAXFEV', '4000')), 'xatol': 1e-6, 'fatol': 1e-7, 'adaptive': True})
    if -res.fun > best[0]: best = (-res.fun, res.x)
    v, bw, fr = score(best[1], True)
    print('  rest %d: this %.4f  best %.4f deg (worst β %.1f, blocked %.3f)  [%.0f s]' % (st, -res.fun, v, bw, fr, time.time() - t0), flush=True)
v, bw, fr = score(best[1], True)
print('BEST r %.5f NP %d: symmetric %.4f -> full %.4f deg (gain %.4f), blocked fraction %.3f, worst β %.1f' % (r_, NP, v4, v, v - v4, fr, bw))
np.save('Borsuk/agents/cex4/out/c15_stab2_%s_np%d.npy' % (r_, NP), build(best[1])[0]); np.save('Borsuk/agents/cex4/out/c15_stab2_%s_np%d_par.npy' % (r_, NP), best[1])
