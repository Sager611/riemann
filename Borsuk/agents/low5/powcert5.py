"""powcert5.py — certificate that NO power diagram of the contacts splits Omega5 at one five-contact configuration (agent low5).
Claim (exact, after verification): for every weight vector w (w_0 = 0, |w_j| <= W), some power cell of the rational contacts
contains x, y in Omega5 with |x - y| >= 1 (x, y strictly inside the ball). Boxes of the weight box [-W, W]^4, each with one pair
(x, y) and one cell a such that for ALL w in the box: |x - p_b|^2 - |x - p_a|^2 >= hi(w_b) - lo(w_a) (b != a), same for y.
Outside the box: normalisation lemma (dead cells, W >= 2R + 0.01), see POWCERT.md.
Usage: powcert5.py CONF.json OUT.json [DEN=4096] [W=5/4 (dyadic, so float box splitting is exact)] [maxboxes=200000]"""
import numpy as np, sys, json, math, time
from fractions import Fraction as Fr
sys.path.insert(0, '.')
from fd import cells_diam2
from geom5 import power_cells
from scipy.optimize import minimize
J = json.load(open(sys.argv[1])); OUT = sys.argv[2]
DEN = int(sys.argv[3]) if len(sys.argv) > 3 else 4096; Wb = Fr(sys.argv[4]) if len(sys.argv) > 4 else Fr(5, 4)
MAXB = int(sys.argv[5]) if len(sys.argv) > 5 else 200000
P0 = np.array(J['P'], float); r0 = float(J['r'])
# ---- rational contacts on |p|^2 = R (as in falsify5.py)
def four_squares(k):
    for a in range(math.isqrt(k), -1, -1):
        for b in range(min(a, math.isqrt(k - a * a)), -1, -1):
            for c in range(min(b, math.isqrt(k - a * a - b * b)), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return (a, b, c, d)
k = int(round(r0 * DEN * DEN)); R = Fr(k, DEN * DEN); Nq = [Fr(t, DEN) for t in four_squares(k)]; sc = math.sqrt(float(R) / r0)
def rat(v, den=10 ** 12): return [Fr(round(float(t) * den), den) for t in v]
def second_point(base, centre, target):
    w_ = rat(np.array(target, float) - np.array([float(t) for t in base]))
    ww = sum(t * t for t in w_); nw = sum((base[i] - centre[i]) * w_[i] for i in range(4)); t = -2 * nw / ww
    return [base[i] + t * w_[i] for i in range(4)]
Pq = [second_point(Nq, [Fr(0)] * 4, sc * P0[a]) for a in range(5)]
assert all(sum(t * t for t in p) == R for p in Pq)
assert all(sum((Pq[a][i] - Pq[b][i]) ** 2 for i in range(4)) <= 1 for a in range(5) for b in range(5))
P = np.array([[float(t) for t in p] for p in Pq]); r = float(R); W = float(Wb)
assert W >= 2 * math.sqrt(r) + 0.01
SL = 1e-9   # float slack target
def dsq(x): return ((x - P) ** 2).sum(1)
def pair_ok(x, y, a, lo, hi, slack=SL):
    """float check: x, y in Omega5 strictly, |x-y|^2 >= 1 + slack, in cell a for all w in the box (lo, hi: arrays of 5)."""
    if x @ x > r - slack or y @ y > r - slack: return False
    dx, dy = dsq(x), dsq(y)
    if dx.max() > 1 - slack or dy.max() > 1 - slack: return False
    if ((x - y) ** 2).sum() < 1 + slack: return False
    for b in range(5):
        if b == a: continue
        need = hi[b] - lo[a]
        if dx[b] - dx[a] < need + slack or dy[b] - dy[a] < need + slack: return False
    return True
def robust_pair(lo, hi, rng):
    wc = (lo + hi) / 2; best = None
    wd, xp, xm = cells_diam2(P, r, power_cells(P, wc), None, nstart=10, iters=25, seed=int(rng.integers(1 << 30)))
    for a in np.argsort(-wd):
        if wd[a] <= 1.0: break
        x0, y0 = xp[a], xm[a]
        def cons(u):
            x, y, t = u[:4], u[4:8], u[8]; dx, dy = dsq(x), dsq(y)
            out = [r - 4 * SL - x @ x, r - 4 * SL - y @ y, ((x - y) ** 2).sum() - 1 - 4 * SL]
            out += list(1 - 4 * SL - dx) + list(1 - 4 * SL - dy)
            out += [dx[b] - dx[a] - (hi[b] - lo[a]) - t for b in range(5) if b != a] + [dy[b] - dy[a] - (hi[b] - lo[a]) - t for b in range(5) if b != a]
            return np.array(out)
        res = minimize(lambda u: -u[8], np.r_[x0, y0, -1.0], method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}], options={'maxiter': 300, 'ftol': 1e-13})
        u = res.x
        if cons(u).min() >= -1e-12 and (best is None or u[8] > best[0]): best = (u[8], a, u[:4].copy(), u[4:8].copy())
        if best is not None and best[0] > 0.02: break
    return best
rng = np.random.default_rng(1); t0 = time.time()
stack = [(np.r_[0.0, -W * np.ones(4)], np.r_[0.0, W * np.ones(4)])]
cache = []; leaves = []; nb = 0
while stack:
    lo, hi = stack.pop(); nb += 1
    if nb > MAXB: print('MAXBOXES'); break
    hit = None
    for (a, x, y) in cache[-60:][::-1]:
        if pair_ok(x, y, a, lo, hi, 2 * SL): hit = (a, x, y); break
    if hit is None:
        bp = robust_pair(lo, hi, rng)
        if bp is not None and bp[0] >= 0:
            hit = (bp[1], bp[2], bp[3])
            if pair_ok(hit[1], hit[2], hit[0], lo, hi, 2 * SL): cache.append(hit)
            else: hit = None
        elif bp is not None:
            cache.append((bp[1], bp[2], bp[3]))
    if hit is not None:
        leaves.append(([str(Fr(t)) for t in lo], [str(Fr(t)) for t in hi], int(hit[0]), hit[1].tolist(), hit[2].tolist())); continue
    j = 1 + int(np.argmax(hi[1:] - lo[1:]))
    if hi[j] - lo[j] < 1e-4: print('BOX TOO SMALL', lo, hi); break
    m = (lo[j] + hi[j]) / 2
    l1, h1 = lo.copy(), hi.copy(); h1[j] = m; l2, h2 = lo.copy(), hi.copy(); l2[j] = m
    stack += [(l1, h1), (l2, h2)]
    if nb % 200 == 0: print(json.dumps({'boxes': nb, 'leaves': len(leaves), 'stack': len(stack), 'sec': round(time.time() - t0, 1)}), flush=True)
done = not stack
print(json.dumps({'done': done, 'boxes': nb, 'leaves': len(leaves), 'sec': round(time.time() - t0, 1)}))
json.dump({'R': str(R), 'W': str(Wb), 'contacts': [[str(t) for t in p] for p in Pq], 'leaves': leaves, 'complete': done, 'src': sys.argv[1]}, open(OUT, 'w'))
