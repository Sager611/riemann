"""B&B over sorted lambda-boxes for one facet bound max c.s over R'-relaxation (agent dr5; float LP, numerical).
Relaxation per box: McCormick identities + PSD cuts + eta cuts + slice t0 <= s_01 <= t1 + OBBT on s bounds.
Usage: bb_facet.py T0 T1 DIRSPEC WMIN MAXLP   DIRSPEC = 'k' (coordinate k) or 'k,l,sg' ((e_k + sg e_l)/sqrt2)"""
import sys, time, heapq, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from coverlib import *
from scipy.optimize import minimize
T0, T1 = float(sys.argv[1]), float(sys.argv[2]); spec = sys.argv[3]; WMIN = float(sys.argv[4]); MAXLP = int(sys.argv[5])
c10 = np.zeros(10)
if ',' in spec:
    k, l, sg = [int(v) for v in spec.split(',')]; c10[k] = 1; c10[l] = sg; c10 /= np.sqrt(2)
else: c10[int(spec)] = 1
LMIN, LMAX = 183/2000, 0.25
nlp = 0
def eta_cut_rows(lo, hi, v):
    s = v[:10]; q = 1 - s; Q = np.zeros((5, 5)); rows = []
    for k_, (a, b) in enumerate(PR): Q[a, b] = Q[b, a] = q[k_]
    for m in range(5):
        T = [b for b in range(5) if b != m]
        f = lambda mu: mu @ Q[m, T] - 0.5 * mu @ Q[np.ix_(T, T)] @ mu
        best = None
        for st in [np.full(4, .25)] + [np.eye(4)[i] for i in range(4)]:
            r_ = minimize(f, st, method='SLSQP', bounds=[(0, 1)] * 4, constraints=[{'type': 'eq', 'fun': lambda mu: mu.sum() - 1}])
            if best is None or r_.fun < best.fun: best = r_
        mu = np.clip(best.x, 0, None); mu /= mu.sum(); d2 = f(mu)
        if hi[m] ** 2 * d2 < 1 / 256 - 1e-12:
            row = np.zeros(NV); const = 0.0
            for i, kq in enumerate(T): row[kk(m, kq)] += mu[i]; const += mu[i]
            for i in range(4):
                for j in range(i + 1, 4): row[kk(T[i], T[j])] -= mu[i] * mu[j]; const -= mu[i] * mu[j]
            rows.append((row, const - (1 / 16) ** 2 / hi[m] ** 2))
    return rows
def solve_box(lo, hi, smax):
    """returns (value, smax_tightened) or (None, None) if infeasible."""
    global nlp
    ex = []
    e = np.zeros(NV); e[0] = 1; ex.append((e, T1)); ex.append((-e, -T0))
    for rnd in range(2):
        R = Relax(lo, hi, smax=smax, extra=ex)
        # OBBT on s
        newmax = smax.copy()
        for k_ in range(10):
            cc = np.zeros(NV); cc[k_] = 1
            for it in range(20):
                val, v = R.lpmax(cc); nlp += 1
                if val is None: return None, None
                rows = eta_cut_rows(lo, hi, v)
                if not rows: break
                for row, rhs in rows: R.Aub = np.vstack([R.Aub, row]); R.bub = np.r_[R.bub, rhs]; ex.append((row, rhs))
            newmax[k_] = min(smax[k_], val + 1e-9)
        if np.allclose(newmax, smax, atol=1e-4): smax = newmax; break
        smax = newmax
    R = Relax(lo, hi, smax=smax, extra=ex); cc = np.zeros(NV); cc[:10] = c10
    for it in range(20):
        val, v = R.lpmax(cc); nlp += 1
        if val is None: return None, None
        rows = eta_cut_rows(lo, hi, v)
        if not rows: break
        for row, rhs in rows: R.Aub = np.vstack([R.Aub, row]); R.bub = np.r_[R.bub, rhs]
    return val, smax
w = 1 / 32; grid = np.arange(np.floor(LMIN / w) * w, LMAX + 1e-12, w); heap = []; t0 = time.time()
smax0 = np.array([max(0.0, 1 - (1/16 / 0.25) ** 2)] * 10)
for l0 in grid:
    for l1 in grid[grid >= l0 - 1e-12]:
        for l2 in grid[grid >= l1 - 1e-12]:
            for l3 in grid[grid >= l2 - 1e-12]:
                lo = np.array([l0, l1, l2, l3, 0.0]); hi = lo + w
                lo = np.maximum(lo, LMIN); hi = np.minimum(hi, LMAX)
                if np.any(lo[:4] > hi[:4]): continue
                lo4 = max(1 - hi[:4].sum(), lo[3], LMIN); hi4 = min(1 - lo[:4].sum(), LMAX)
                if lo4 > hi4: continue
                lo[4], hi[4] = lo4, hi4
                sm = np.array([max(0.0, 1 - (1/16 / min(hi[i], hi[j])) ** 2) for i, j in PR])
                val, sm2 = solve_box(lo, hi, sm)
                if val is not None: heapq.heappush(heap, (-val, len(heap) + 1000 * nlp, lo, hi, sm2))
print('initial boxes', len(heap), 'top', -heap[0][0] if heap else None, 'nlp', nlp, 't', round(time.time() - t0, 1), flush=True)
cnt = 0
while heap and nlp < MAXLP:
    negv, _, lo, hi, sm = heapq.heappop(heap)
    wid = hi - lo; j = int(np.argmax(wid[:4]))
    if wid[j] <= WMIN:
        heapq.heappush(heap, (negv, -1, lo, hi, sm)); break
    for half in (0, 1):
        lo2 = lo.copy(); hi2 = hi.copy(); mid = (lo[j] + hi[j]) / 2
        if half == 0: hi2[j] = mid
        else: lo2[j] = mid
        lo2[4] = max(1 - hi2[:4].sum(), lo2[3], LMIN, lo[4]); hi2[4] = min(1 - lo2[:4].sum(), LMAX, hi[4])
        if lo2[4] > hi2[4] or np.any(lo2[:4] > hi2[:4]): continue
        val, sm2 = solve_box(lo2, hi2, sm.copy())
        if val is not None: heapq.heappush(heap, (-val, cnt, lo2, hi2, sm2)); cnt += 1
    if cnt % 20 == 0: print('nlp', nlp, 'top', round(-heap[0][0], 4) if heap else None, 'nboxes', len(heap), 't', round(time.time() - t0, 1), flush=True)
print('FINAL top', round(-heap[0][0], 5) if heap else None, 'top box', np.round(heap[0][2], 4).tolist() if heap else None, np.round(heap[0][3], 4).tolist() if heap else None, 'nlp', nlp, 't', round(time.time() - t0, 1))

