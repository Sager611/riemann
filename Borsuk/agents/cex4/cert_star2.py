#!/usr/bin/env python3
"""cex4: RIGOROUS (outward-rounded interval) lower bound for E_1 of the exact contact star X_0 at r = 1/3 — v2 of cert_star.py after
the reviewer's gaps (cone witness built from clipped coefficients; all accepted-box tests in outward-rounded interval arithmetic;
masses accumulated with a rigorous summation-error deduction; final bound rounded down).  Reduction: cert_star.md (reviewed: no gap).
Chart about v_4 = -(1,1,1,1)/2 of the closed-form simplex v_j = (sqrt5/2) e_j + (1 - sqrt5)/8 (j <= 3):
   n(z) = v_4 + M z,  M = [[1,0,0],[-1,1,0],[0,-1,1],[0,0,-1]] (columns sum to 0, so M z ⊥ v_4, |n|^2 = 1 + |Mz|^2),
   dmu = h sqrt(det M^T M) |n|^-4 dz = 2 |n|^-4 dz  (h = |v_4| = 1, det M^T M = 4),
   C_4 = {z : <z, M_j> <= sqrt5/2, j = 0..3}  (M_j = row j: <Mz, v_j> = (sqrt5/2) <M_j, z>).
Events in C_4 (u = n/|n|): A: a unit v in C_4 = cone(-v_0..-v_3) with <u, v> <= -1/2; B: u/2 +- (sqrt3/2) e in C_4 for a unit e ⊥ u.
Accepted box (dyadic endpoints, inside C_4):  A: v* = sum_j a_j (-v_j), a_j >= 0 floats (exact rationals), satisfies
<n, v*> + |n||v*|/2 < 0 at the 8 corners (convex in z);  B: f0 (any vector) satisfies sqrt3 |H_j N^2 - F G_j| < G_j sqrt(|f0|^2 N^2 - F^2)
on the box (F = <f0, n>, G_j = <n, w_j>, w_j = v_4 - v_j, H_j = <f0, w_j>, N^2 = |n|^2).  Box mass >= vol * 2 / (max N^2)^2.
P[A] = 5 mu(A ∩ C_4)/(2 pi^2), likewise B.  Usage: cert_star2.py MAXLEVEL MINFRAC OUT.json"""
import sys, json, time, itertools, math, numpy as np
MAXLEV, MINFRAC, OUT = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]; t0 = time.time()
dn = lambda x: np.nextafter(x, -np.inf); up = lambda x: np.nextafter(x, np.inf)
class I:
    __slots__ = ('lo', 'hi')
    __array_priority__ = 1000
    def __init__(s, lo, hi=None): s.lo = np.asarray(lo, float); s.hi = np.asarray(lo if hi is None else hi, float)
    def __add__(s, o): o = o if isinstance(o, I) else I(o); return I(dn(s.lo + o.lo), up(s.hi + o.hi))
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, I) else I(o); return I(dn(s.lo - o.hi), up(s.hi - o.lo))
    def __neg__(s): return I(-s.hi, -s.lo)
    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o); p = np.stack(np.broadcast_arrays(s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi))
        return I(dn(p.min(0)), up(p.max(0)))
    __rmul__ = __mul__
    def sq(s):
        a, b = s.lo * s.lo, s.hi * s.hi; lo = np.where((s.lo <= 0) & (s.hi >= 0), 0.0, np.minimum(a, b))
        return I(np.where(lo > 0, dn(lo), 0.0), up(np.maximum(a, b)))
    def sqrt(s): return I(dn(np.sqrt(np.maximum(s.lo, 0))), up(np.sqrt(np.maximum(s.hi, 0))))
    def absmax(s): return np.maximum(np.abs(s.lo), np.abs(s.hi))
S5 = I(dn(math.sqrt(5)), up(math.sqrt(5))); S3 = I(dn(math.sqrt(3)), up(math.sqrt(3)))
# exact simplex as intervals: V[j][i]
def vcomp(j, i):
    if j == 4: return I(-0.5)
    return (S5 * 0.5 if i == j else I(0.0)) + (I(1.0) - S5) * 0.125
Vi = [[vcomp(j, i) for i in range(4)] for j in range(5)]
Mm = np.array([[1, 0, 0], [-1, 1, 0], [0, -1, 1], [0, 0, -1]], float)
HALF_S5 = S5 * 0.5
# float copies for witnesses / refinement (non-rigorous parts)
s5f = math.sqrt(5); Vf = np.vstack([s5f / 2 * np.eye(4) + (1 - s5f) / 8, -0.5 * np.ones((1, 4))]); v4 = Vf[4]
GEN = -Vf[:4]; Wf = v4[None] - Vf[:4]
corners01 = np.array(list(itertools.product((0, 1), repeat=3)), float)
def nvec_f(z): return v4[None] + z @ Mm.T
SUBS = [S for k in range(1, 5) for S in itertools.combinations(range(4), k)]
GS = {S: GEN[list(S)] for S in SUBS}; MS = {S: np.linalg.solve(GS[S] @ GS[S].T, GS[S]) for S in SUBS}
def proj_coef(a):
    """coefficients alpha >= 0 (clipped) of the projection of rows a onto cone(GEN) via KKT face enumeration (float)."""
    bestc = np.zeros((len(a), 4)); bn = np.zeros(len(a))
    for S in SUBS:
        al = a @ MS[S].T; pr = al @ GS[S]; res = a - pr; okS = (al >= -1e-12).all(1)
        oth = [j for j in range(4) if j not in S]
        if oth: okS &= (res @ GEN[oth].T <= 1e-12).all(1)
        nr = np.linalg.norm(pr, axis=1); upd = okS & (nr > bn); bn[upd] = nr[upd]
        cf = np.zeros((len(a), 4)); cf[:, list(S)] = np.maximum(al, 0); bestc[upd] = cf[upd]
    return bestc, bn
def eventA_f(z):
    u = nvec_f(z); u /= np.linalg.norm(u, axis=1, keepdims=True); cf, nr = proj_coef(-u); return nr - 0.5, cf
TRI = list(itertools.combinations(range(4), 3)); SG = np.array(list(itertools.product((1, -1), repeat=3)), float)
def eventB_f(z):
    c = nvec_f(z); c /= np.linalg.norm(c, axis=1, keepdims=True); t = c @ Wf.T; n = len(c); best = np.zeros(n); fb = np.zeros((n, 4))
    for tri in TRI:
        d = [j for j in range(4) if j not in tri][0]; Mt = np.zeros((n, 4, 4)); Mt[:, :3, :] = Wf[list(tri)][None]; Mt[:, 3, :] = c
        for s in SG:
            rhs = np.zeros((n, 4)); rhs[:, :3] = s[None] * t[:, list(tri)]
            e = np.linalg.solve(Mt, rhs[:, :, None])[:, :, 0]
            feas = np.abs(e @ Wf[d]) <= t[:, d] * (1 + 1e-9) + 1e-12; nr = np.linalg.norm(e, axis=1); upd = feas & (nr > best); best[upd] = nr[upd]; fb[upd] = e[upd]
    return best - math.sqrt(3), fb
# rigorous helpers on boxes (z intervals per coordinate) and on corners (exact dyadic points)
def n_of(zi):
    """interval n = v_4 + M z for z given as 3 intervals (arrays)."""
    return [I(-0.5) + (zi[0] if i == 0 else (I(0.0) - zi[0] if i == 1 else I(0.0))) + (zi[1] if i == 1 else (I(0.0) - zi[1] if i == 2 else I(0.0))) + (zi[2] if i == 2 else (I(0.0) - zi[2] if i == 3 else I(0.0))) for i in range(4)]
def dot(a, b): s = a[0] * b[0]
def dotI(a, b):
    s = a[0] * b[0]
    for k in range(1, 4): s = s + a[k] * b[k]
    return s
def inside_cell(lo, hi):
    """rigorous: every z of the box satisfies <z, M_j> <= sqrt5/2."""
    zi = [I(lo[:, k], hi[:, k]) for k in range(3)]
    forms = [zi[0], zi[1] - zi[0], zi[2] - zi[1], I(0.0) - zi[2]]
    ok = np.ones(len(lo), bool)
    for f in forms: ok &= f.hi < HALF_S5.lo
    return ok
def certA_rig(lo, hi, cf):
    """cf: n x 4 nonnegative coefficients; witness v* = sum_j cf_j (-v_j) (exact cone point).  Check corners rigorously."""
    vs = [I(0.0) - (I(cf[:, 0]) * Vi[0][i] + I(cf[:, 1]) * Vi[1][i] + I(cf[:, 2]) * Vi[2][i] + I(cf[:, 3]) * Vi[3][i]) for i in range(4)]
    vnorm = (vs[0].sq() + vs[1].sq() + vs[2].sq() + vs[3].sq()).sqrt()
    ok = (cf.sum(1) > 0) & (cf.min(1) >= 0)
    for cb in corners01:
        z = np.where(cb > 0, hi, lo); zi = [I(z[:, k]) for k in range(3)]; n = n_of(zi)
        N = (n[0].sq() + n[1].sq() + n[2].sq() + n[3].sq()).sqrt()
        val = dotI(n, vs) + N * vnorm * 0.5
        ok &= val.hi < 0
    return ok
def certB_rig(lo, hi, f0):
    zi = [I(lo[:, k], hi[:, k]) for k in range(3)]; n = n_of(zi); fI = [I(f0[:, k]) for k in range(4)]
    N2 = n[0].sq() + n[1].sq() + n[2].sq() + n[3].sq()
    # F = <f0, n> as a linear form in z (each z_k once): <f0, v4> + sum_k (M^T f0)_k z_k
    MtF = [fI[0] - fI[1], fI[1] - fI[2], fI[2] - fI[3]]
    F = (fI[0] + fI[1] + fI[2] + fI[3]) * -0.5 + MtF[0] * zi[0] + MtF[1] * zi[1] + MtF[2] * zi[2]
    f2 = fI[0].sq() + fI[1].sq() + fI[2].sq() + fI[3].sq()
    rad = f2 * N2 - F.sq(); ok = rad.lo > 0; sq = rad.sqrt()
    for j in range(4):
        w = [Vi[4][i] - Vi[j][i] for i in range(4)]
        # G_j = <n, w_j> = <v4, w_j> + <M z, w_j>;  <v4, w_j> = 5/4 exactly;  <Mz, w_j> = -<Mz, v_j> = -(sqrt5/2) <M_j, z>
        Mj = [(zi[0]), (zi[1] - zi[0]), (zi[2] - zi[1]), (I(0.0) - zi[2])][j]
        G = I(1.25) - HALF_S5 * Mj
        H = dotI(fI, w)
        E = H * N2 - F * G
        lhs = up(S3.hi * E.absmax()); rhs = G.lo * sq.lo
        ok &= (G.lo > 0) & (up(lhs) < dn(rhs))
    return ok
def mass_lo(lo, hi):
    """rigorous lower bound of mu(box) = int 2 |n|^-4 dz >= vol * 2 / (max N^2)^2 (max of the convex N^2 at a corner)."""
    mx = np.zeros(len(lo))
    for cb in corners01:
        z = np.where(cb > 0, hi, lo); zi = [I(z[:, k]) for k in range(3)]; n = n_of(zi)
        mx = np.maximum(mx, (n[0].sq() + n[1].sq() + n[2].sq() + n[3].sq()).hi)
    vol = I(hi[:, 0] - lo[:, 0]) * I(hi[:, 1] - lo[:, 1]) * I(hi[:, 2] - lo[:, 2])     # dyadic sides: exact
    den = I(mx) * I(mx)
    return dn(dn(vol.lo * 2.0) / up(den.hi))
# initial dyadic grid [-4, 4]^3, side 1/2
K0 = 16; g = np.linspace(-4, 4, K0 + 1); idx = np.array(list(itertools.product(range(K0), repeat=3)))
LO0 = g[idx]; HI0 = g[idx + 1]
act = {'A': (LO0, HI0), 'B': (LO0.copy(), HI0.copy())}; masses = {'A': [], 'B': []}; log = []; CH = 100000
mu_cell = 2 * math.pi ** 2 / 5
for lev in range(MAXLEV + 1):
    for ev in ('A', 'B'):
        LO, HI = act[ev]
        if len(LO) == 0: continue
        RL, RH = [], []; acc = 0; und = 0.0
        for s0 in range(0, len(LO), CH):
            lo, hi = LO[s0:s0 + CH].astype(np.float64), HI[s0:s0 + CH].astype(np.float64)
            Cz = lo[:, None, :] + (hi - lo)[:, None, :] * corners01[None]
            forms = np.stack([Cz[:, :, 0], Cz[:, :, 1] - Cz[:, :, 0], Cz[:, :, 2] - Cz[:, :, 1], -Cz[:, :, 2]], 2)   # n x 8 x 4
            outside = (forms > s5f / 2 + 1e-12).all(1).any(1)
            lo, hi = lo[~outside], hi[~outside]
            if not len(lo): continue
            ins = inside_cell(lo, hi); ctr = (lo + hi) / 2
            sl, wit = (eventA_f if ev == 'A' else eventB_f)(ctr)
            cert = np.zeros(len(lo), bool)
            if ins.any():
                ii = np.flatnonzero(ins & (sl > 0))
                if len(ii): cert[ii] = (certA_rig if ev == 'A' else certB_rig)(lo[ii], hi[ii], wit[ii])
            m = mass_lo(lo[cert], hi[cert]) if cert.any() else np.zeros(0)
            masses[ev].append(m); acc += int(cert.sum())
            nz = np.linalg.norm(nvec_f(ctr), axis=1); diam = 1.848 * np.linalg.norm(hi - lo, axis=1) / np.maximum(nz - 1.848 * np.linalg.norm(hi - lo, axis=1), 0.5)
            far = sl < -(1.0 if ev == 'A' else 4.0) * diam
            vol = np.prod(hi - lo, axis=1); mhi = vol * 2 / np.maximum(nz - 1.848 * np.linalg.norm(hi - lo, axis=1), 1.0) ** 4
            ref = ~cert & ~far & (mhi > MINFRAC * mu_cell); und += mhi[~cert & ~far].sum()
            RL.append(lo[ref]); RH.append(hi[ref])
        lo = np.vstack(RL).astype(np.float32) if RL else np.zeros((0, 3), np.float32); hi = np.vstack(RH).astype(np.float32) if RH else np.zeros((0, 3), np.float32)
        assert np.all(lo.astype(np.float64) == np.vstack(RL)) if RL else True
        tot = float(np.sum(np.concatenate(masses[ev]))) if masses[ev] else 0.0
        log.append(dict(level=lev, ev=ev, certified_boxes=acc, certified_mu_float=tot, undetermined_mu_est=float(und), refine=len(lo), sec=round(time.time() - t0, 1)))
        print(json.dumps(log[-1]), flush=True)
        if lev < MAXLEV and len(lo):
            mid = ((lo.astype(np.float64) + hi.astype(np.float64)) / 2).astype(np.float32); L = []; H = []
            for cb in corners01: L.append(np.where(cb > 0, mid, lo).astype(np.float32)); H.append(np.where(cb > 0, hi, mid).astype(np.float32))
            act[ev] = (np.vstack(L), np.vstack(H))
        else: act[ev] = (lo[:0], hi[:0])
# rigorous summation: |fl(sum) - sum| <= gamma_n * sum|x|, gamma_n = n u / (1 - n u), u = 2^-53 (all terms >= 0)
res = {}
for ev in ('A', 'B'):
    x = np.concatenate(masses[ev]) if masses[ev] else np.zeros(1); n = len(x); u = 2.0 ** -53; gam = n * u / (1 - n * u)
    s = float(np.sum(x)); res[ev] = dn(s - up(gam * up(s * (1 + 4 * u))) - 1e-300)
PI = I(dn(math.pi), up(math.pi)); denom = PI.sq() * 2.0
PA = dn((res['A'] * 5.0) / denom.hi); PB = dn((res['B'] * 5.0) / denom.hi); E = dn(PA + PB)
fl5 = lambda x: math.floor(x * 1e5) / 1e5
out = dict(mu_A_lower=res['A'], mu_B_lower=res['B'], P_A_lower=PA, P_B_lower=PB, E1_lower=E, E1_lower_rounded_down_5dp=fl5(E), log=log)
print('RIGOROUS: P(A) >= %.5f  P(B) >= %.5f  E_1(X_0) >= %.5f (rounded down; raw %r)' % (fl5(PA), fl5(PB), fl5(E), E))
json.dump(out, open(OUT, 'w'), indent=1)
