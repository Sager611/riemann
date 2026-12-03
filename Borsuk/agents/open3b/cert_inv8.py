"""cert_inv8.py = cert_inv7.py with ADAPTIVE patch refinement (coarse 2° patches; only patches whose slack margin is <= 0
are split, down to a 0.2° floor; the colour k must work for every surviving patch).  cert_inv6.py = cert_inv5.py with the y-dependence of the patch exclusion bounded EXACTLY: for g(y, u) = <u, y − q> − |y − q|²/2 − c
(q = 0 or p_k) the maximum over the y-box of <u0, y − q> − |y − q|²/2 is separable and attained at y_i − q_i = clip(u0_i, lo_i − q_i,
hi_i − q_i); the u-patch adds rpc·max_box |y − q|.  cert_inv5.py = cert_inv4.py with (i) patch size floor 0.6° (the needed resolution is the slack, ~1.4° at the hard corner),
(ii) bisection weighted by each coordinate's contribution to the error bound (y: ~188°/unit, γ: 0.5°/°), (iii) depth-first order.
Soundness unchanged: every check is the same inequality with outward margins.  cert_inv4.py (reviewer fixes 2026-12-02: patch radius with cos at the lower latitude; certified upper bounds on d(u, T_k) by
feasible witnesses; boxes enlarged by 1e-9 against float gaps; frame cached at the exact key) — cert_inv.py: certificate (floating point with outward Lipschitz margins) for THEOREM INV (open3b NORMAL.md N6):
every Π-rotation-invariant crux body at r = 1/3 is fitted by NC(β) for every β.
By F-inv, the cell of y = (w, s e), 0 < s <= 1/2, lies in C(y) = {u = (u_W, t e) unit : s <= t <= s + 1/2, <y, u> >= (|y|²+1−R²)/2,
<y − p_k, u> >= |y − p_k|²/2}; need some k with C(y) ⊂ O_k(β) for every relative angle γ (ĉ_β = R_γ e).  Points with |y| < t* fit
(F-shell); points with s = 0 lie within 14.94° of a contact with cells inside cap(p̂_k, 39.1°) (checked separately).
Symmetries (frame-preserving): W-rotation by 120° (cells relabelled), W-reflection fixing p̂_0, Π-reflection across ĉ (γ -> −γ):
domain w in the wedge of W-angles [90°, 150°], s in (0, 1/2], γ in [0°, 180°].  e = e3 (u_4 = 0).
Box test: u-patches (θ, ψ grid, u = (cos θ cos ψ, cos θ sin ψ, sin θ, 0)); a patch is EXCLUDED if a constraint fails on all of
box × patch (Lipschitz upper bound < 0); otherwise it must have slack_k(u, γ) > 0 throughout: slack_k(u0, γ0) − r_patch − Δγ/2 > MARG.
Boxes failing are bisected (longest side, in normalised units) down to MINW.  Usage: cert_inv.py H0 MAXDEPTH"""
import sys, itertools, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from sym_fan import frame
R = 1 / np.sqrt(3); TS = (np.sqrt(5) - 1) / np.sqrt(6); EPS = np.degrees(np.arccos(np.sqrt(5 / 6))); CAPR = 65.9; MARG = 1e-6
th = np.radians([90, 210, 330]); P = R * np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]; PH = P / R
SUBS = [s for r_ in range(1, 5) for s in itertools.combinations(range(4), r_)]
def make_pn(V):
    """returns dk(X, k) = CERTIFIED (up to float rounding of a dot product) UPPER bound in degrees on the angle from each row of X to the
    cell T_k = {z : <z, V_k - V_j> >= 0}: compute the numerical projection p onto cone(T_k), push it into the cone along V_k
    (<V_k, V_k - V_j> = 5/4 > 0) until every facet inequality holds with margin 1e-12, and return angle(u, p') (+1e-9 deg);
    if the projection is ~0 (u at >= 90 deg from the cone) return 180."""
    GEN = [np.array([-V[m] for m in range(5) if m != k]) for k in range(5)]
    FAC = [np.array([V[k] - V[j] for j in range(5) if j != k]) for k in range(5)]
    PRE = [[(np.linalg.inv(G[list(s)] @ G[list(s)].T) @ G[list(s)], G[list(s)]) for s in SUBS] for G in GEN]
    def dk(X, k):
        G = GEN[k]; P_ = np.zeros_like(X); done = np.all(X @ G.T <= 1e-14, 1)
        for M, Gs in PRE[k]:
            lam = X @ M.T; Pp = lam @ Gs; Rr = X - Pp
            ok = np.all(lam >= -1e-12, 1) & np.all(Rr @ G.T <= 1e-10, 1) & ~done
            P_[ok] = Pp[ok]; done |= ok
        nrm = np.linalg.norm(P_, axis=1); out = np.full(len(X), 180.0)
        good = nrm > 1e-9
        Pg = P_[good] / nrm[good, None]
        viol = np.maximum(0.0, -(Pg @ FAC[k].T).min(1)) + 1e-12             # how far outside (in facet units)
        Pg = Pg + (viol / 1.25)[:, None] * V[k][None]                         # <V_k, facet normal> = 5/4
        assert np.all(Pg @ FAC[k].T >= 0), 'witness not feasible'
        Pg /= np.linalg.norm(Pg, axis=1, keepdims=True)
        out[good] = np.degrees(np.arccos(np.clip(np.sum(X[good] * Pg, 1), -1, 1))) + 1e-9
        return out
    return dk
H0, MAXD = float(sys.argv[1]), int(sys.argv[2]); GLO, GHI = float(sys.argv[3]), float(sys.argv[4]); TAG = sys.argv[5]
# frame relative to e = e3: ĉ = (cos γ, sin γ) in Π
_PNC = {}
def slacks(U, gam):
    key = round(float(gam), 9)
    if key not in _PNC:
        if len(_PNC) > 4000: _PNC.clear()
        _PNC[key] = make_pn(frame(0.0, np.radians(key)))
    pn = _PNC[key]
    sl = np.stack([EPS - pn(U, k) for k in range(5)], 1)
    capang = np.degrees(np.arccos(np.clip(U @ PH.T, -1, 1))) + 1e-9
    sl[:, :3] = np.maximum(sl[:, :3], CAPR - capang)
    return sl
def check_box(lo, hi, h):
    """lo, hi: arrays (w1, w2, s, gamma_deg).  Returns True if certified."""
    yc = np.r_[(lo[:3] + hi[:3]) / 2, 0.0]; ry = np.linalg.norm((hi[:3] - lo[:3]) / 2) + 1e-9; gc = (lo[3] + hi[3]) / 2; dg = (hi[3] - lo[3]) / 2 + 1e-9
    # domain prefilters (Lipschitz): skip if surely |y| < t*, or surely outside the ball / a contact ball
    ny = np.linalg.norm(yc)
    if ny + ry < TS: return True
    if ny - ry > R + 1e-12: return True
    for p in P:
        if np.linalg.norm(yc - p) - ry > 1 + 1e-12: return True
    slo, shi = max(lo[2], 0.0), hi[2]
    if slo > 0.5: return True
    t_lo, t_hi = slo, min(1.0, shi + 0.5)
    thl, thh = np.arcsin(t_lo), np.arcsin(t_hi)
    yh = yc / ny; angy = np.arcsin(min(1.0, ry / max(ny - ry, 1e-9))) if ny > ry else np.pi
    blo = np.r_[lo[:3] - 1e-9, 0.0]; bhi = np.r_[hi[:3] + 1e-9, 0.0]
    QS = [(np.zeros(4), (1 - R * R) / 2)] + [(p, 0.0) for p in P]
    def patches(TC, SC, a_, b_):
        """centres (T, S), half-widths a_ (theta), b_ (psi): return U, rp (rad), keep mask"""
        U = np.c_[np.cos(TC) * np.cos(SC), np.cos(TC) * np.sin(SC), np.sin(TC), np.zeros(len(TC))]
        rp = np.sqrt(a_ ** 2 + (np.cos(np.maximum(TC - a_, 0.0)) * b_) ** 2) * (1 + 1e-9) + 1e-12
        keep = np.arccos(np.clip(U @ yh, -1, 1)) <= np.radians(30.0) + angy + rp + 1e-9
        rpc = 2 * np.sin(rp / 2)
        for q, cst in QS:
            L, H = blo - q, bhi - q
            Vv = np.clip(U, L, H); best = np.sum(U * Vv - Vv * Vv / 2, 1); vmax = np.sqrt(np.sum(np.maximum(L * L, H * H)))
            keep &= best + rpc * vmax - cst + 1e-12 >= 0
        return U, rp, keep
    # coarse grid
    h0 = np.radians(2.0)
    nth = max(1, int(np.ceil((thh - thl) / h0))); dth = (thh - thl) / nth
    npsi = max(8, int(np.ceil(2 * np.pi / h0))); dps = 2 * np.pi / npsi
    T, S = np.meshgrid(thl + dth * (np.arange(nth) + 0.5), dps * (np.arange(npsi) + 0.5), indexing='ij')
    TC, SC = T.ravel(), S.ravel(); A_ = np.full(len(TC), dth / 2); B_ = np.full(len(TC), dps / 2)
    U, rp, keep = patches(TC, SC, A_, B_)
    TC, SC, A_, B_, U, rp = TC[keep], SC[keep], A_[keep], B_[keep], U[keep], rp[keep]
    if len(U) == 0: return True
    sl0 = slacks(U, gc)                                                        # (n, 5) slack at centres
    floor = np.radians(max(h / 2, dg / 2))                                     # finest half-width: no finer than the gamma error warrants
    order = np.argsort(-(sl0 - np.degrees(rp)[:, None]).min(0))
    for k in order:
        Tk, Sk, Ak, Bk, Uk, rk, sk = TC, SC, A_, B_, U, rp, sl0[:, k]
        ok_k = True
        while True:
            bad = sk - np.degrees(rk) - dg - MARG <= 0
            if not bad.any(): break
            if np.any(Ak[bad] <= floor) or np.any(Bk[bad] <= floor): ok_k = False; break
            # split the bad patches into 4
            Tb, Sb, Ab, Bb = Tk[bad], Sk[bad], Ak[bad] / 2, Bk[bad] / 2
            T4 = np.concatenate([Tb - Ab, Tb - Ab, Tb + Ab, Tb + Ab]); S4 = np.concatenate([Sb - Bb, Sb + Bb, Sb - Bb, Sb + Bb])
            A4 = np.concatenate([Ab] * 4); B4 = np.concatenate([Bb] * 4)
            U4, r4, k4 = patches(T4, S4, A4, B4)
            T4, S4, A4, B4, U4, r4 = T4[k4], S4[k4], A4[k4], B4[k4], U4[k4], r4[k4]
            if len(U4) == 0: break
            s4 = slacks(U4, gc)[:, k]
            Tk, Sk, Ak, Bk, Uk, rk, sk = T4, S4, A4, B4, U4, r4, s4
        if ok_k: return True
    return False

t0 = time.time()
# initial boxes over the wedge in W-angle [90, 150] deg: use (w1, w2) bounding box of the wedge, s in [0, 0.5], gamma in [0, 180]
W1 = (-0.5, 0.0); W2 = (0.0, R)          # wedge 90..150 deg lies in x <= 0, y >= 0 (generous bounding box)
stack = []
n0 = [8, 8, 8, max(1, int(round((GHI - GLO) / 10)))]
lo0 = np.array([W1[0], W2[0], 0.0, GLO]); hi0 = np.array([W1[1], W2[1], 0.5, GHI])
step = (hi0 - lo0) / np.array(n0)
for idx in itertools.product(*[range(n) for n in n0]):
    lo = lo0 + step * np.array(idx); hi = lo + step
    # wedge prefilter: skip boxes entirely outside the W-angle wedge [90,150] (angle of (w1,w2))
    corners = np.array([[a, b] for a in (lo[0], hi[0]) for b in (lo[1], hi[1])])
    angs = np.degrees(np.arctan2(corners[:, 1], corners[:, 0]))
    if (angs.max() < 90 - 1e-9) or (angs.min() > 150 + 1e-9): continue
    stack.append((lo, hi, 0))
deep = []; done = fail = 0; failed = []; vol_tot = sum(np.prod(h - l) for l, h, _ in stack); vol_done = 0.0; tlast = time.time()
scale = np.array([40.0, 40.0, 40.0, 0.5])   # error contribution (deg) per unit width: y via the cell over-approximation, gamma via Lipschitz
from collections import deque
stack = deque(stack)
import os
TLIM = float(os.environ.get('TLIM', '1e9'))
while stack:
    if time.time() - t0 > TLIM: print('time limit reached', flush=True); break
    lo, hi, dep = stack.pop()
    if check_box(lo, hi, 0.2):
        done += 1; vol_done += np.prod(hi - lo)
        if time.time() - tlast > 60:
            tlast = time.time(); print(f'  certified {done} boxes ({vol_done / vol_tot:.5f} of the volume), failed {fail}, stack {len(stack)}, depth {dep}, {time.time() - t0:.0f}s', flush=True)
        continue
    if dep >= MAXD: fail += 1; failed.append((lo, hi)); continue
    j = int(np.argmax((hi - lo) * scale)); mid = (lo[j] + hi[j]) / 2
    a_hi = hi.copy(); a_hi[j] = mid; b_lo = lo.copy(); b_lo[j] = mid
    stack.append((lo, a_hi, dep + 1)); stack.append((b_lo, hi, dep + 1))
    if (done + fail) % 5000 == 0: print(f'  boxes certified {done}, failed {fail}, stack {len(stack)}, {time.time() - t0:.0f}s', flush=True)
np.save(f'Borsuk/agents/open3b/out/inv6_deep_{TAG}.npy', np.array([np.r_[a, b] for a, b in deep]) if deep else np.zeros((0, 8)))
print(f'CERT INV [{GLO}, {GHI}] deg: certified boxes {done} ({vol_done / vol_tot:.6f} of the volume), FAILED boxes {fail} (max depth {MAXD}); {time.time() - t0:.0f}s', flush=True)
if failed:
    np.save(f'Borsuk/agents/open3b/aws/cert_inv_failed_{TAG}.npy', np.array([np.r_[a, b] for a, b in failed]))
    for a, b in failed[:5]: print('  failed box lo', np.round(a, 4).tolist(), 'hi', np.round(b, 4).tolist())
