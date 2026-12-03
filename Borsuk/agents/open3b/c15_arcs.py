"""c15_arcs.py - RIGOROUS transversal (forbidden-arc) certificate that C15* blocks EVERY anchored normal cover NC(α, β) for every cap
radius ρ <= 90° − ε* (open3b, review 0012).  For pole 0 with witnessed directions W_0 = {ŷ_0, u_01, u_02, u_03, y_0 − y_120, y_0 − y_240}
(all in N(y_0) in every crux body ⊇ C15*), a box I = [α0, α1] × [β0, β1] is CERTIFIED for colour k if some u ∈ W_0 and some λ >= 0 give
n = Σ_j λ_j (V_k − V_j) (a vector of the dual cone of T_k, so T_k ⊂ {<n, ·> >= 0}) with  max_{(α,β) ∈ I} <n(α,β), u> + |n|/√6 < 0,
hence d(u, T_k(α,β)) > ε* (sin ε* = 1/√6); for k <= 3 also <u, p̂_k> <= 1/√6 (u outside the open cap of radius 90° − ε*; every witness
has <u, p̂_k> ∈ {−1/2, 1/4, 0}).  Then N(y_0) fits no O_k on I.  n(α,β) = R^W_α R^Π_β n(0,0) (the frame rotates rigidly), so
<n(α,β), u> = <n0, R^W_{−α} R^Π_{−β} u>, enclosed with mpmath interval arithmetic.  C15* is invariant under the Π-rotation by 120°, so
pole i blocks I + 120°·i in β.  λ comes from the float projection at the box centre (any λ >= 0 is valid; only the inequality is checked).
Usage: c15_arcs.py DB DA AMAX   (β step DB deg dividing 120, α step DA, α ∈ [−AMAX, AMAX])"""
import sys, itertools
import numpy as np
from scipy.optimize import nnls
import mpmath
from mpmath import iv
iv.dps = 40
DB, DA, AMAX = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
S3 = iv.sqrt(3); R = 1 / S3; S56 = iv.sqrt(iv.mpf(5) / 6); S6 = iv.sqrt(6)
def ivvec(xs): return [iv.mpf(x) if not isinstance(x, type(S3)) else x for x in xs]
# contacts (W-angles 90, 210, 330) as exact interval vectors in W
PH = [[iv.mpf(0), iv.mpf(1)], [-S3 / 2, iv.mpf(-0.5)], [S3 / 2, iv.mpf(-0.5)]]
def frame0():
    # V_k(0,0) = (sqrt(5/6) p̂_k, (1, 0)/sqrt6), V_4, V_5 = (0, 0, e(180° ± t)), cos t = sqrt6/4
    V = [[S56 * PH[k][0], S56 * PH[k][1], 1 / S6, iv.mpf(0)] for k in range(3)]
    ct = S6 / 4; st = iv.sqrt(1 - ct * ct)
    V.append([iv.mpf(0), iv.mpf(0), -ct, st]); V.append([iv.mpf(0), iv.mpf(0), -ct, -st])
    return V
V0 = frame0()
for a in range(5):
    for b in range(5):
        g = sum(V0[a][i] * V0[b][i] for i in range(4)); tgt = 1 if a == b else -0.25
        if not (g.a <= tgt <= g.b) and abs(float(g.mid) - tgt) > 1e-30: raise SystemExit('frame not regular')
# witnesses of pole 0 (b̂ = e3)
W = [[iv.mpf(0), iv.mpf(0), iv.mpf(1), iv.mpf(0)]]
for k in range(3): W.append([-PH[k][0] / 2, -PH[k][1] / 2, S3 / 2, iv.mpf(0)])
W.append([iv.mpf(0), iv.mpf(0), S3 / 2, iv.mpf(-0.5)]); W.append([iv.mpf(0), iv.mpf(0), S3 / 2, iv.mpf(0.5)])
for k in range(3):
    for u in W:
        c = u[0] * PH[k][0] + u[1] * PH[k][1]
        if not c.b <= (1 / S6).a: raise SystemExit('cap condition fails for a witness')   # reviewer: compare with the LOWER end of 1/√6
Wf = np.array([[float(x.mid) for x in u] for u in W]); Vf = np.array([[float(x.mid) for x in v] for v in V0])
def rotWP(x, a, b):   # rotate W-part by a and Π-part by b (radians, floats)
    ca, sa, cb, sb = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
    return np.array([ca * x[0] - sa * x[1], sa * x[0] + ca * x[1], cb * x[2] - sb * x[3], sb * x[2] + cb * x[3]])
def proj_cone(u, G):   # nearest point of cone(G rows) to u (G: generators as rows)
    lam, _ = nnls(G.T, u); return G.T @ lam
def certify_box(a0, a1, b0, b1, k):
    am, bm = np.radians(float(a0 + a1) / 2), np.radians(float(b0 + b1) / 2)
    a0, a1, b0, b1 = (iv.mpf(x.numerator) / x.denominator for x in (a0, a1, b0, b1))
    Vm = np.array([rotWP(v, am, bm) for v in Vf]); gens = np.array([-Vm[j] for j in range(5) if j != k]); dual = np.array([Vm[k] - Vm[j] for j in range(5) if j != k])
    for ui, u in enumerate(Wf):
        p = proj_cone(u, gens); n = p - u
        if np.linalg.norm(n) < 1e-9: continue
        lam, res = nnls(dual.T, n); lam = np.maximum(lam, 0)
        # n0 = sum lam_j (V_k(0) - V_j(0)) as intervals
        js = [j for j in range(5) if j != k]
        n0 = [sum(iv.mpf(float(lam[t])) * (V0[k][i] - V0[js[t]][i]) for t in range(4)) for i in range(4)]
        nn = iv.sqrt(sum(x * x for x in n0))
        A = iv.mpf([-a1, -a0]) * iv.pi / 180; B = iv.mpf([-b1, -b0]) * iv.pi / 180      # reviewer: exact degree endpoints, outward-rounded radians
        uu = W[ui]; ca, sa, cb, sb = iv.cos(A), iv.sin(A), iv.cos(B), iv.sin(B)
        ur = [ca * uu[0] - sa * uu[1], sa * uu[0] + ca * uu[1], cb * uu[2] - sb * uu[3], sb * uu[2] + cb * uu[3]]
        val = sum(n0[i] * ur[i] for i in range(4)) + nn / S6
        if val.b < 0: return ui
    return None
from fractions import Fraction
fDB, fDA, fAM = Fraction(sys.argv[1]), Fraction(sys.argv[2]), Fraction(sys.argv[3])
if (360 / fDB).denominator != 1 or (120 / fDB).denominator != 1: raise SystemExit('DB must divide 120 exactly')
if fAM > 0 and (2 * fAM / fDA).denominator != 1: raise SystemExit('DA must divide 2*AMAX exactly')
alphas = [-fAM + i * fDA for i in range(int(2 * fAM / fDA))] if fAM > 0 else [Fraction(0)]
nb = int(360 / fDB); shift = int(120 / fDB); ok_all = True; worst = []
for a0 in alphas:
    a1 = a0 + (fDA if fAM > 0 else 0)
    blocked = np.zeros(nb, bool)
    for t in range(nb):
        b0, b1 = t * fDB, (t + 1) * fDB
        if all(certify_box(a0, a1, b0, b1, k) is not None for k in range(5)): blocked[t] = True
    cover = blocked | np.roll(blocked, shift) | np.roll(blocked, 2 * shift)
    print(f'α ∈ [{float(a0):.2f}, {float(a1):.2f}]: pole-0 certified β-intervals {blocked.sum()}/{nb}; covered by the three poles: {cover.sum()}/{nb}', flush=True)
    ok_all &= bool(cover.all())
print(f'CERTIFIED: C15* blocks NC(α, β) for every β and every α in [−{AMAX}, {AMAX}], every cap radius <= 90° − ε*: {ok_all}', flush=True)
