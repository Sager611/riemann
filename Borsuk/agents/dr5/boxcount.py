"""Count sorted lambda-boxes whose polytope P(B) (s, r) meets sum s >= D0P7 (agent dr5; pilot step 1; float LP, numerical).
P(B): lam_a in [lo_a, hi_a] (sorted lam_0 <= ... <= lam_4, sum 1), r in [3/8, R1]:
  sum_b lo_b s_ab <= 1 - 2r - lo_a ;  sum_b hi_b s_ab >= 1 - 2r - hi_a ;  0 <= s_ab <= 1 - (H/min(hi_a,hi_b))^2 ;
  sum_{a<b} lo_a lo_b s_ab <= (1 - minsq)/2 - r ;  sum_{a<b} hi_a hi_b s_ab >= (1 - maxsq)/2 - r ;  sum s >= D0.
Usage: boxcount.py NBITS [R1]"""
import sys, itertools, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR, D0P7
NB = int(sys.argv[1]); R1 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.3795
w = 2.0 ** -NB; LMIN = 183 / 2000; LMAX = 0.25; H = 1 / 16
K = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return K[(min(i, j), max(i, j))]
def minsq(lo, hi):
    # min sum lam^2 s.t. sum = 1, lo <= lam <= hi: water filling
    a, b = 0.0, 1.0
    for _ in range(100):
        t = (a + b) / 2
        if np.clip(t, lo, hi).sum() < 1: a = t
        else: b = t
    return float(np.sum(np.clip((a + b) / 2, lo, hi) ** 2))
def maxsq(lo, hi):
    # max of convex sum lam^2 on box cap {sum = 1}: vertices have all but one coordinate at a bound
    best = 0.0
    for free in range(5):
        others = [i for i in range(5) if i != free]
        for bits in itertools.product([0, 1], repeat=4):
            v = np.zeros(5)
            for q, i in enumerate(others): v[i] = hi[i] if bits[q] else lo[i]
            v[free] = 1 - v[others].sum()
            if lo[free] - 1e-12 <= v[free] <= hi[free] + 1e-12: best = max(best, float(np.sum(v ** 2)))
    return best
def polytope(lo, hi, R0=3/8, R1=R1, D0=D0P7):
    A = []; b = []   # A [s(10), r] <= b
    for a in range(5):
        cl = np.zeros(11); ch = np.zeros(11)
        for c in range(5):
            if c != a: cl[kk(a, c)] = lo[c]; ch[kk(a, c)] = hi[c]
        cl[10] = 2; A.append(cl); b.append(1 - lo[a])          # sum lo s + 2r <= 1 - lo_a
        ch = -ch; ch[10] = -2; A.append(ch); b.append(-(1 - hi[a]))   # sum hi s + 2r >= 1 - hi_a
    ll = np.zeros(11); hh = np.zeros(11)
    for k, (i, j) in enumerate(PR): ll[k] = lo[i] * lo[j]; hh[k] = hi[i] * hi[j]
    ll[10] = 1; A.append(ll); b.append((1 - minsq(lo, hi)) / 2)
    hh = -hh; hh[10] = -1; A.append(hh); b.append(-(1 - maxsq(lo, hi)) / 2)
    e = np.r_[-np.ones(10), 0]; A.append(e); b.append(-D0)
    ub = [max(0.0, 1 - (H / min(hi[i], hi[j])) ** 2) for i, j in PR]
    bounds = [(0, u) for u in ub] + [(R0, R1)]
    return np.array(A), np.array(b), bounds
grid = np.arange(np.floor(LMIN / w) * w, LMAX + 1e-12, w)
cnt = 0; feas = []
for l0 in grid:
    for l1 in grid[grid >= l0 - 1e-12]:
        for l2 in grid[grid >= l1 - 1e-12]:
            for l3 in grid[grid >= l2 - 1e-12]:
                lo = np.array([l0, l1, l2, l3, 0.0]); hi = lo + w; hi[4] = 0
                lo = np.maximum(lo, LMIN); hi = np.minimum(hi, LMAX)
                lo4 = max(1 - hi[:4].sum(), lo[3], LMIN); hi4 = min(1 - lo[:4].sum(), LMAX)
                if lo4 > hi4: continue
                if np.any(lo[:4] > hi[:4]): continue
                lo[4], hi[4] = lo4, hi4
                cnt += 1
                A, b, bnds = polytope(lo, hi)
                res = linprog(np.zeros(11), A_ub=A, b_ub=b, bounds=bnds, method='highs')
                if res.status == 0: feas.append((lo.copy(), hi.copy()))
print('w', w, 'boxes', cnt, 'feasible (sum s >= D0P7)', len(feas))
if feas:
    F = np.array([np.r_[l, h] for l, h in feas])
    print('lam ranges over feasible boxes: lo', np.round(F[:, :5].min(0), 4), 'hi', np.round(F[:, 5:].max(0), 4))
np.save('Borsuk/agents/dr5/out/feas_%d.npy' % NB, np.array([np.r_[l, h] for l, h in feas]) if feas else np.zeros((0, 10)))

