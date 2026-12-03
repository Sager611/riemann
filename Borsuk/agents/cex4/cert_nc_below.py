#!/usr/bin/env python3
"""cex4: RIGOROUS β-coverage certificate for the exact configuration of nc_exact_below.py (outward-rounded interval arithmetic, mpmath.iv).
Claim: for every β ∈ [0°, 360°) some pole y_i has a normal-cone vertex set W_i = {b̂_i, u_i0, u_i1, u_i2, w_i+, w_i−} (exact, Q(√3)) with,
for EVERY k = 1..5, a vertex u ∉ O_k(β) (O_k = N°_ε*(T_k(β)) ∪ cap°(p̂_k, 65.9°) for k <= 3, N°_ε*(T_k(β)) for k = 4, 5).
Method: at grid points β_j = j h, rigorous lower bounds of depth_i(β_j) = min_k max_{u ∈ W_i} m_k(u), m_k(u) = min(d(u, T_k) − ε*, ∠(u, p̂_k) − 65.9°)
(k <= 3) or d(u, T_k) − ε* (k = 4, 5); d(u, T) >= arccos |u − y| for any y in the polar cone T° (Moreau), y = float witness u − P_T(u) shifted by
−τ V_k (so <y, V_m> >= τ/4 > 0 for m != k, verified in intervals); depth is 1-Lipschitz in β (frame(β+Δ) = Π-rotation by Δ of frame(β)),
so max_i depth_i(β_j) > h/2 for all j proves every β blocked.  Usage: cert_nc_below.py PREFIX [H_DEG]"""
import sys, json, itertools, numpy as np
from mpmath import iv, mp, mpf
from fractions import Fraction as Fr
PRE = sys.argv[1]; H = float(sys.argv[2]) if len(sys.argv) > 2 else 0.25
iv.dps = 30; mp.dps = 30
def iv_acos(x):
    """outward enclosure of arccos on [-1, 1] via 2 atan(sqrt((1 - x)/(1 + x))) (monotone)."""
    one = iv.mpf(1)
    lo = max(mpf(x.a), mpf(-1) + mpf('1e-25')); hi = min(mpf(x.b), mpf(1))
    xx = iv.mpf([lo, hi])
    return 2 * iv.atan(iv.sqrt((one - xx) / (one + xx)))
J = json.load(open(PRE + '.json'))
if len(J['wp']) != 4 or len(J['wm']) != 4: raise SystemExit('FAIL: partner dimension')
if not (0 < H <= 2.0): raise SystemExit('FAIL: step H must be in (0, 2]')
S3 = iv.sqrt(3)
def q(s):
    """JSON scalar (a rational string) -> exact interval: Fraction parsed directly, numerator/denominator as intervals (reviewer fix)."""
    f = Fr(s); return iv.mpf(f.numerator) / iv.mpf(f.denominator)
def ivfrac(x): return iv.mpf(str(Fr(x)))      # exact binary float -> interval
R = q(J['R']); a = q(J['a']); b = q(J['b'])
half = iv.mpf('0.5'); s32 = S3 / 2
CS = {0: (iv.mpf(1), iv.mpf(0)), 90: (iv.mpf(0), iv.mpf(1)), 120: (-half, s32), 210: (-s32, -half), 240: (-half, -s32), 330: (s32, -half)}
Ph = [[CS[t][0], CS[t][1], iv.mpf(0), iv.mpf(0)] for t in (90, 210, 330)]
Bh = [[iv.mpf(0), iv.mpf(0), CS[t][0], CS[t][1]] for t in (0, 120, 240)]
def rot(v, deg):
    c, s = CS[deg]; return [v[0], v[1], c * v[2] - s * v[3], s * v[2] + c * v[3]]
wp = [q(t) for t in J['wp']]; wm = [q(t) for t in J['wm']]
W = []
for i in range(3):
    U = [[-a * Ph[k][m] + b * Bh[i][m] for m in range(4)] for k in range(3)]
    W.append([Bh[i]] + U + [rot(wp, 120 * i), rot(wm, 120 * i)])
Wf = [[np.array([float(mpf(x.mid)) for x in u]) for u in Wi] for Wi in W]
HH = iv.mpf(H) * iv.pi / 360                                    # h/2 in radians
C1 = iv.sqrt(iv.mpf(5) / 6) * iv.cos(HH) - iv.sqrt(iv.mpf(1) / 6) * iv.sin(HH)      # cos(ε* + h/2)
C2 = iv.cos(iv.mpf('65.9') * iv.pi / 180 + HH)                                      # cos(65.9° + h/2)
def dot(x, y): return x[0] * y[0] + x[1] * y[1] + x[2] * y[2] + x[3] * y[3]
def frame_iv(be_deg):
    be = iv.mpf(be_deg) * iv.pi / 180; cb, sb = iv.cos(be), iv.sin(be); r6 = iv.sqrt(6); s56 = iv.sqrt(iv.mpf(5) / 6); r25 = iv.sqrt(iv.mpf('2.5')) / 2
    c = [cb / r6, sb / r6]; e = [-sb, cb]; V = []
    for t in (90, 210, 330): V.append([s56 * CS[t][0], s56 * CS[t][1], c[0], c[1]])
    V.append([iv.mpf(0), iv.mpf(0), -iv.mpf('1.5') * c[0] + r25 * e[0], -iv.mpf('1.5') * c[1] + r25 * e[1]])
    V.append([iv.mpf(0), iv.mpf(0), -iv.mpf('1.5') * c[0] - r25 * e[0], -iv.mpf('1.5') * c[1] - r25 * e[1]])
    return V
SUBS = [S for kk in range(1, 5) for S in itertools.combinations(range(4), kk)]
def proj_float(G, u):
    best, bp = -1.0, np.zeros(4)
    if (G @ u <= 1e-14).all(): return np.zeros(4)
    for S in SUBS:
        GS = G[list(S)]; lam = np.linalg.solve(GS @ GS.T, GS @ u)
        if (lam < -1e-12).any(): continue
        pr = lam @ GS; res = u - pr; oth = [j for j in range(4) if j not in S]
        if oth and (G[oth] @ res > 1e-10).any(): continue
        if np.linalg.norm(pr) > best: best, bp = np.linalg.norm(pr), pr
    return bp
TAU = 1e-12
def outside_simplex_part(u_iv, u_f, V_iv, V_f, k):
    """rigorous: d(u, T_k) >= ε* + h/2, via a polar-cone witness y (|P_T u| <= |u − y| <= cos(ε* + h/2))."""
    G = -np.delete(V_f, k, 0); y = u_f - proj_float(G, u_f) - TAU * V_f[k]
    y_iv = [ivfrac(t) for t in y]
    for m in range(5):
        if m != k and not (dot(y_iv, V_iv[m]).a > 0): return False
    dd = sum(((u_iv[t] - y_iv[t]) ** 2 for t in range(4)), iv.mpf(0))
    return dd.b < (C1 * C1).a and C1.a > 0
def outside_cap(u_iv, k): return dot(u_iv, Ph[k]).b < C2.a
grid = np.arange(0, 360, H); fails = []; usage = {}
for be in grid:
    V_iv = frame_iv(be); V_f = np.array([[float(mpf(x.mid)) for x in v] for v in V_iv])
    blocked = False
    for i in range(3):
        allk = True
        for k in range(5):
            okk = False
            for t, (u_iv, u_f) in enumerate(zip(W[i], Wf[i])):
                if outside_simplex_part(u_iv, u_f, V_iv, V_f, k) and (k > 2 or outside_cap(u_iv, k)):
                    okk = True; usage[(k, t)] = usage.get((k, t), 0) + 1; break
            if not okk: allk = False; break
        if allk: blocked = True; break
    if not blocked: fails.append(float(be))
print('grid step %.3f deg, %d points; certified-blocked %d; failures %d %s' % (H, len(grid), len(grid) - len(fails), len(fails), fails[:8]))
print('vertex usage (k, vertex index):', sorted(usage.items()))
print('CERTIFIED: every β blocked (Lipschitz step h/2 built into the thresholds)' if not fails else 'NOT certified at this step')
