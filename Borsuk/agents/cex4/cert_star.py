#!/usr/bin/env python3
"""cex4: CERTIFIED lower bound for E_1 of the exact compact contact star X_0 = {p, q, r} ∪ Sigma_p at r = 1/3
(Sigma_p = circumsphere points at distance 1 from p; ub_adversaries.md §1).  Exactly (proof in cert_star.md):
   E_1(X_0) = P_u[A(u)] + P_u[B(u)],  u uniform on S^3, fixed regular simplex fan v_0..v_4, C(u) the cell of u,
   A(u): C(u) contains a unit v with <u, v> <= -1/2           (cell of p^ reaches Sigma_p; u = Q^-1 p^),
   B(u): C(u) contains u/2 +- (sqrt3/2) e for a unit e ⊥ u    (cell of -p^ holds an antipodal pair of Sigma_p; u = -Q^-1 p^),
and by symmetry P[A] = 5 mu(A ∩ C_0) / (2 pi^2), likewise B.  Gnomonic chart about v_0: n(z) = v_0 + Bz (z in R^3), u = n/|n|,
dmu = (1 + |z|^2)^-2 dz; C_0 = {<z, b_j> <= 5/4} (b_j = B^T v_j).  Boxes in z are refined adaptively; a box counts only if it lies
inside C_0 with margin ETA and carries a certified witness on all of it:
   A: a fixed unit v* ∈ C_0 with  <v_0, v*> + <z, B^T v*> + |n(z)|/2 <= -ETA  at the 8 corners (convex in z => whole box);
   B: a fixed f0 with  sqrt3 |H_j N^2 - F G_j| <= G_j sqrt(|f0|^2 N^2 - F^2) - ETA  in interval arithmetic over the box
      (F = <f0, n>, G_j = <n, w_j>, w_j = v_0 - v_j, H_j = <f0, w_j>, N^2 = |n|^2): then e = P_{u^perp} f0 / |.| works.
Box measure: vol * (1 + max|z|^2)^-2 (lower bound).  ETA = 1e-9 dominates every floating-point error (all terms O(10), < 100
operations).  Usage: cert_star.py MAXLEVEL MINFRAC OUT.json"""
import sys, json, time, itertools, numpy as np
from scipy.optimize import nnls
MAXLEV, MINFRAC, OUT = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
ETA = 1e-9; t0 = time.time(); S3 = np.sqrt(3.0)
s5 = np.sqrt(5); V = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))])
assert np.allclose(V @ V.T, 1.25 * np.eye(5) - 0.25, atol=1e-14)
v0 = V[0]; B = np.linalg.svd(v0[None])[2][1:].T                     # 4 x 3, orthonormal basis of v0^perp
bj = V[1:] @ B                                                        # rows b_j (4 x 3)
GEN = -V[1:]                                                          # cone generators of C_0
W = v0[None] - V[1:]                                                  # rows w_j
BtW = W @ B                                                           # rows B^T w_j
corners01 = np.array(list(itertools.product((0, 1), repeat=3)), float)
def nvec(z): return v0[None] + z @ B.T
SUBS = [S for k in range(1, 5) for S in itertools.combinations(range(4), k)]
GS = {S: GEN[list(S)] for S in SUBS}; MS = {S: np.linalg.solve(GS[S] @ GS[S].T, GS[S]) for S in SUBS}   # alpha = a @ MS^T
def proj_cone(a):
    """Euclidean projection of rows a onto the simplicial cone K = cone(GEN rows) (exact KKT enumeration over the 15 faces)."""
    best = np.zeros_like(a); bn = np.zeros(len(a))
    for S in SUBS:
        al = a @ MS[S].T; pr = al @ GS[S]; res = a - pr
        okS = (al >= -1e-12).all(1)
        oth = [j for j in range(4) if j not in S]
        if oth: okS &= (res @ GEN[oth].T <= 1e-12).all(1)
        nr = np.linalg.norm(pr, axis=1); upd = okS & (nr > bn); best[upd] = pr[upd]; bn[upd] = nr[upd]
    return best, bn
def eventA_slack(z):
    """|P_K(-u)| - 1/2 at points z (>= 0 iff A); witness v* = P_K(-u)/|P_K(-u)|."""
    u = nvec(z); u /= np.linalg.norm(u, axis=1, keepdims=True); pr, nr = proj_cone(-u)
    vs = np.where(nr[:, None] > 0, pr / np.maximum(nr, 1e-300)[:, None], 0); return nr - 0.5, vs
TRI = list(itertools.combinations(range(4), 3)); SG = np.array(list(itertools.product((1, -1), repeat=3)), float)
def eventB_slack(z):
    """max |e| over {e ⊥ c : |<e, w_j>| <= <c, w_j>} minus tan 60 = sqrt3 (>= 0 iff B); witness f0 = farthest vertex, normalised."""
    c = nvec(z); c /= np.linalg.norm(c, axis=1, keepdims=True); t = c @ W.T; n = len(c)
    best = np.zeros(n); fbest = np.zeros((n, 4))
    for tri in TRI:
        d = [j for j in range(4) if j not in tri][0]
        M = np.zeros((n, 4, 4)); M[:, :3, :] = W[list(tri)][None]; M[:, 3, :] = c
        for s in SG:
            rhs = np.zeros((n, 4)); rhs[:, :3] = s[None] * t[:, list(tri)]
            try: e = np.linalg.solve(M, rhs[:, :, None])[:, :, 0]
            except np.linalg.LinAlgError: continue
            feas = np.abs(e @ W[d]) <= t[:, d] * (1 + 1e-9) + 1e-12
            nr = np.linalg.norm(e, axis=1); upd = feas & (nr > best); best[upd] = nr[upd]; fbest[upd] = e[upd]
    fs = np.where(best[:, None] > 0, fbest / np.maximum(best, 1e-300)[:, None], 0); return best - S3, fs
def box_geom(lo, hi):
    C = lo[:, None, :] + (hi - lo)[:, None, :] * corners01[None]      # n x 8 x 3
    zz = (C * C).sum(2); zmax2 = zz.max(1)
    zmin2 = (np.maximum(0, np.maximum(lo, -hi)) ** 2).sum(1)
    inside = (C @ bj.T <= 1.25 - ETA).all(axis=(1, 2))
    outside = (C @ bj.T > 1.25).all(axis=1).any(axis=1)
    vol = np.prod(hi - lo, axis=1); mlo = vol / (1 + zmax2) ** 2; mhi = vol / (1 + zmin2) ** 2
    return C, zmin2, zmax2, inside, outside, mlo, mhi
def certA(C, vs):
    val = (vs @ v0)[:, None] + np.einsum('nkd,nd->nk', C, vs @ B) + 0.5 * np.sqrt(1 + (C * C).sum(2))
    return (val <= -ETA).all(1) & (np.abs(vs).sum(1) > 0)
def iv_mul(a_lo, a_hi, b_lo, b_hi):
    p = np.stack([a_lo * b_lo, a_lo * b_hi, a_hi * b_lo, a_hi * b_hi]); return p.min(0), p.max(0)
def certB(C, zmin2, zmax2, fs):
    ok = np.abs(fs).sum(1) > 0
    F = (fs @ v0)[:, None] + np.einsum('nkd,nd->nk', C, fs @ B); F_lo, F_hi = F.min(1), F.max(1)
    N2_lo, N2_hi = 1 + zmin2, 1 + zmax2; f2 = (fs * fs).sum(1)
    F2_hi = np.maximum(F_lo ** 2, F_hi ** 2)
    rad = f2 * N2_lo - F2_hi; ok &= rad > 0; sq = np.sqrt(np.maximum(rad, 0))
    for j in range(4):
        G = 1.25 + np.einsum('nkd,d->nk', C, BtW[j]); G_lo, G_hi = G.min(1), G.max(1)
        H = fs @ W[j]
        HN_lo, HN_hi = np.minimum(H * N2_lo, H * N2_hi), np.maximum(H * N2_lo, H * N2_hi)
        P_lo, P_hi = iv_mul(F_lo, F_hi, G_lo, G_hi)
        E_lo, E_hi = HN_lo - P_hi, HN_hi - P_lo
        lhs = S3 * np.maximum(np.abs(E_lo), np.abs(E_hi)); rhs = G_lo * sq
        ok &= (G_lo > 0) & (lhs <= rhs - ETA)
    return ok
# initial grid over the bounding box of the chart image of C_0 (vertices z = -4 B^T v_a, |z|^2 = 15)
Vz = -4 * bj; lo0 = Vz.min(0) - 1e-6; hi0 = Vz.max(0) + 1e-6; K0 = 16
g = [np.linspace(lo0[i], hi0[i], K0 + 1) for i in range(3)]
idx = np.array(list(itertools.product(range(K0), repeat=3)))
lo = np.stack([g[i][idx[:, i]] for i in range(3)], 1); hi = np.stack([g[i][idx[:, i] + 1] for i in range(3)], 1)
mu_cell = 2 * np.pi ** 2 / 5
res = {'A': 0.0, 'B': 0.0}; act = {'A': (lo, hi), 'B': (lo.copy(), hi.copy())}; log = []
CH = 100000
for lev in range(MAXLEV + 1):
    for ev in ('A', 'B'):
        LO, HI = act[ev]
        if len(LO) == 0: continue
        nbox = 0; und = 0.0; RL, RH = [], []
        for s0 in range(0, len(LO), CH):
            lo, hi = LO[s0:s0 + CH], HI[s0:s0 + CH]
            C, zmin2, zmax2, inside, outside, mlo, mhi = box_geom(lo, hi)
            keep = ~outside; lo, hi, C, zmin2, zmax2, inside, mlo, mhi = lo[keep], hi[keep], C[keep], zmin2[keep], zmax2[keep], inside[keep], mlo[keep], mhi[keep]
            nbox += len(lo)
            ctr = (lo + hi) / 2; diam = np.linalg.norm(hi - lo, axis=1) / np.sqrt(1 + zmin2)   # bound on the u-diameter of the box
            sl, wit = (eventA_slack if ev == 'A' else eventB_slack)(ctr)
            cert = inside & (certA(C, wit) if ev == 'A' else certB(C, zmin2, zmax2, wit))
            res[ev] += mlo[cert].sum()
            Kl = 1.0 if ev == 'A' else 4.0          # A: rigorous (projection norm 1-Lipschitz in u); B: heuristic (dropping is safe)
            far = sl < -Kl * diam
            ref = ~cert & ~far & (mhi > MINFRAC * mu_cell)
            und += mhi[~cert & ~far].sum(); RL.append(lo[ref]); RH.append(hi[ref])
        lo = np.vstack(RL); hi = np.vstack(RH)
        log.append(dict(level=lev, ev=ev, boxes=nbox, certified_mu=float(res[ev]), undetermined_mu_hi=float(und), refine=len(lo), sec=round(time.time() - t0, 1)))
        print(json.dumps(log[-1]), flush=True)
        if lev < MAXLEV and len(lo):
            mid = (lo + hi) / 2; L = []; H = []
            for cb in corners01:
                L.append(np.where(cb > 0, mid, lo)); H.append(np.where(cb > 0, hi, mid))
            act[ev] = (np.vstack(L), np.vstack(H))
        else:
            act[ev] = (lo[:0], hi[:0])
PA = 5 * res['A'] / (2 * np.pi ** 2); PB = 5 * res['B'] / (2 * np.pi ** 2)
out = dict(P_A_lower=PA, P_B_lower=PB, E1_lower=PA + PB, log=log, eta=ETA)
print('CERTIFIED: P(A) >= %.5f  P(B) >= %.5f  E_1(X_0) >= %.5f' % (PA, PB, PA + PB)); json.dump(out, open(OUT, 'w'), indent=1)
