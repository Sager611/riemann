"""fancert5.py — box certificate that NO central simplex fan (apex o, any rotation Q in O(4)) splits Omega5 at one five-contact
configuration (agent low5). PILOT / certificate generator. O(4) = {x -> L(qL) R(conj qR) x} ∪ {x -> L(qL) R(conj qR) conj(x)}, qL, qR unit
quaternions in cube-face charts (qL on the four positive faces: ± identification). A box B (6 chart coordinates) is a leaf when one
pair x, y in Omega5 with |x - y| >= 1 lies in one closed cone C_i(Q) for every Q in B: <x, Q (u_i - u_j)> >= |x| |u_i - u_j| (rho_L +
rho_R) + SAFE for all j, rho = Euclidean radius of the chart box (radial projection from |v| >= 1 is 1-Lipschitz, ||L(q) - L(q0)|| = |q - q0|).
Floats with an explicit safety margin SAFE = 1e-9 (all quantities O(1)); an interval re-check of the leaves is a separate step.
Usage: fancert5.py CONF.json OUT.json [maxboxes] [component(s) e.g. 0,1] [charts subset e.g. 0-63]"""
import numpy as np, sys, json, time, itertools
sys.path.insert(0, '.')
from geom5 import simplex_dirs, fan_cells
from fd import cells_diam2
from scipy.optimize import minimize
J = json.load(open(sys.argv[1])); OUT = sys.argv[2]
import math
from fractions import Fraction as Fr
P0 = np.array(J['P'], float); r0 = float(J['r']); DEN = 4096
def four_squares(k):
    for a in range(math.isqrt(k), -1, -1):
        for b in range(min(a, math.isqrt(k - a * a)), -1, -1):
            for c in range(min(b, math.isqrt(k - a * a - b * b)), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return (a, b, c, d)
kq = int(round(r0 * DEN * DEN)); RQ = Fr(kq, DEN * DEN); Nq = [Fr(t, DEN) for t in four_squares(kq)]; scq = math.sqrt(float(RQ) / r0)
def ratv(v, den=10 ** 12): return [Fr(round(float(t) * den), den) for t in v]
def second_point(base, centre, target):
    w_ = ratv(np.array(target, float) - np.array([float(t) for t in base]))
    ww = sum(t * t for t in w_); nw = sum((base[i] - centre[i]) * w_[i] for i in range(4)); t = -2 * nw / ww
    return [base[i] + t * w_[i] for i in range(4)]
Pq = [second_point(Nq, [Fr(0)] * 4, scq * P0[a]) for a in range(5)]
assert all(sum(t * t for t in p) == RQ for p in Pq)
assert all(sum((Pq[a][i] - Pq[b][i]) ** 2 for i in range(4)) <= 1 for a in range(5) for b in range(5))
P = np.array([[float(t) for t in p] for p in Pq]); r = float(RQ)
MAXB = int(sys.argv[3]) if len(sys.argv) > 3 else 100000
COMPS = [int(c) for c in sys.argv[4].split(',')] if len(sys.argv) > 4 else [0, 1]
CH = sys.argv[5] if len(sys.argv) > 5 else '0-31'
c0, c1 = [int(t) for t in CH.split('-')]
U5 = simplex_dirs(); SAFE = 1e-9; SL = 1e-9
Wd = np.array([[U5[i] - U5[j] for j in range(5) if j != i] for i in range(5)])         # (5, 4, 4)
Wn = np.linalg.norm(Wd, axis=2)
def Lm(q):
    a, b, c, d = q; return np.array([[a, -b, -c, -d], [b, a, -d, c], [c, d, a, -b], [d, -c, b, a]])
def Rm(q):
    a, b, c, d = q; return np.array([[a, -b, -c, -d], [b, a, d, -c], [c, -d, a, b], [d, c, -b, a]])
CONJ = np.diag([1.0, -1, -1, -1])
def chart_q(face, sign, a):
    v = np.empty(4); idx = [k for k in range(4) if k != face]; v[face] = sign; v[idx] = a; return v / np.linalg.norm(v)
def Qmat(comp, fL, aL, fR, sR, aR):
    qL = chart_q(fL, 1.0, aL); qR = chart_q(fR, sR, aR); qRc = qR * np.array([1, -1, -1, -1])
    M = Lm(qL) @ Rm(qRc)
    return M @ CONJ if comp == 1 else M
def in_cone_margin(x, Q, i):
    """min_j <x, Q w_ij> / (|x| |w_ij|) (angular-type margin; >= rho_L + rho_R + SAFE/|x| needed)"""
    val = (Wd[i] @ Q.T) @ x            # rows: (Q w_ij) . x
    return np.min(val / (np.linalg.norm(x) * Wn[i]))
def dsq(x): return ((x - P) ** 2).sum(1)
def pair_ok(x, y, i, Q, rho):
    if x @ x > r - SL or y @ y > r - SL or dsq(x).max() > 1 - SL or dsq(y).max() > 1 - SL: return False
    if ((x - y) ** 2).sum() < 1 + SL: return False
    need = rho + SAFE
    return in_cone_margin(x, Q, i) >= need and in_cone_margin(y, Q, i) >= need
def robust_pair(Q, rho):
    V = U5 @ Q.T
    wd, xp, xm = cells_diam2(P, r, fan_cells(V), None, nstart=10, iters=25, seed=1)
    best = None
    for i in np.argsort(-wd):
        if wd[i] <= 1.0: break
        def cons(u):
            x, y, t = u[:4], u[4:8], u[8]
            out = [r - 4 * SL - x @ x, r - 4 * SL - y @ y, ((x - y) ** 2).sum() - 1 - 4 * SL]
            out += list(1 - 4 * SL - dsq(x)) + list(1 - 4 * SL - dsq(y))
            out += list((Wd[i] @ Q.T) @ x - t * np.linalg.norm(x) * Wn[i]) + list((Wd[i] @ Q.T) @ y - t * np.linalg.norm(y) * Wn[i])
            return np.array(out)
        res = minimize(lambda u: -u[8], np.r_[xp[i], xm[i], -0.5], method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 300, 'ftol': 1e-13})
        u = res.x
        if cons(u).min() >= -1e-12 and (best is None or u[8] > best[0]): best = (u[8], int(i), u[:4].copy(), u[4:8].copy())
        if best is not None and best[0] > 3 * rho + 0.01: break
    return best
t0 = time.time(); leaves = []; nb = 0; cache = []; minh = 1.0; status = 'done'; vol = 0.0
stack = []
for comp in COMPS:
    for ch in range(c0, c1 + 1):
        fL = ch // 8; fR = (ch % 8) % 4; sR = 1.0 if (ch % 8) < 4 else -1.0
        stack.append((comp, fL, fR, sR, np.zeros(6), np.ones(6)))      # centre, half-widths
while stack:
    comp, fL, fR, sR, cen, hw = stack.pop(); nb += 1
    if nb > MAXB: status = 'MAXBOXES'; break
    Q = Qmat(comp, fL, cen[:3], fR, sR, cen[3:]); rho = np.sqrt((hw[:3] ** 2).sum()) + np.sqrt((hw[3:] ** 2).sum())
    hit = None
    for (i, x, y) in cache[-40:][::-1]:
        if pair_ok(x, y, i, Q, rho): hit = (i, x, y); break
    if hit is None:
        bp = robust_pair(Q, rho)
        if bp is not None:
            cache.append((bp[1], bp[2], bp[3]))
            if pair_ok(bp[2], bp[3], bp[1], Q, rho): hit = (bp[1], bp[2], bp[3])
    if hit is not None:
        leaves.append((comp, fL, fR, sR, cen.tolist(), hw.tolist(), hit[0], hit[1].tolist(), hit[2].tolist())); vol += float(np.prod(hw)); continue
    k = int(np.argmax(hw)); h2 = hw.copy(); h2[k] /= 2; minh = min(minh, h2[k])
    if h2[k] < 1e-5: status = 'TOO SMALL'; print('box too small', comp, fL, fR, sR, cen, hw); break
    for s in (-1, 1):
        c2 = cen.copy(); c2[k] += s * h2[k]; stack.append((comp, fL, fR, sR, c2, h2))
    if nb % 500 == 0:
        print(json.dumps({'chart': CH, 'comps': COMPS, 'boxes': nb, 'leaves': len(leaves), 'stack': len(stack), 'min_halfwidth': minh, 'charts_volume_done': float('%.4e' % vol), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'status': status, 'complete': status == 'done' and not stack, 'boxes': nb, 'leaves': len(leaves), 'stack': len(stack), 'min_halfwidth': minh, 'sec': round(time.time() - t0)}))
json.dump({'R': str(RQ), 'contacts': [[str(t) for t in p] for p in Pq], 'r': r, 'P': P.tolist(), 'leaves': leaves, 'status': status, 'complete': status == 'done' and not stack, 'comps': COMPS, 'charts': CH}, open(OUT, 'w'))
