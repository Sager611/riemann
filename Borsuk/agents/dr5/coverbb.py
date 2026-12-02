"""coverbb: rigorous-in-principle cover polytope of one s_01-slice by sorted-lambda boxes (agent dr5; float LP here, exact check later).
For each sorted lambda-box of width W (lambda_0..3 on a grid, lambda_4 = 1 - sum), relaxation (slicelib, McCormick + PSD + eta cuts,
slice T0 <= s_01 <= T1), OBBT on (s, r); infeasible boxes are pruned; else LP max of every facet direction.  beta_c = max over boxes.
Usage: coverbb.py T0 T1 NBITS DIRS.npy OUT.pkl [LAMRANGE lo0,hi0,lo1,hi1,...]"""
import sys, time, pickle, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
import slicelib
from slicelib import *
def face_qp(qm, QT):
    """min over mu in simplex of f(mu) = mu.qm - 1/2 mu' QT mu, by face enumeration (valid cut for any mu anyway)."""
    best = (np.inf, None)
    for mask in range(1, 16):
        S_ = [i for i in range(4) if mask >> i & 1]; n = len(S_)
        if n == 1: mu = np.zeros(4); mu[S_[0]] = 1; f = mu @ qm - 0.5 * mu @ QT @ mu
        else:
            H = -QT[np.ix_(S_, S_)]; g = qm[S_]
            K = np.zeros((n + 1, n + 1)); K[:n, :n] = H; K[:n, n] = 1; K[n, :n] = 1
            rhs = np.r_[-g, 1.0]
            try: sol = np.linalg.solve(K, rhs)
            except np.linalg.LinAlgError: continue
            m_ = sol[:n]
            if np.any(m_ < -1e-12): continue
            mu = np.zeros(4); mu[S_] = np.maximum(m_, 0); mu /= mu.sum(); f = mu @ qm - 0.5 * mu @ QT @ mu
        if f < best[0]: best = (f, mu)
    return best
def eta_rows_fast(v, lamhi):
    s = v[:10]; q = 1 - s; Q = np.zeros((5, 5)); rows = []
    for k_, (a, b) in enumerate(PR): Q[a, b] = Q[b, a] = q[k_]
    for m in range(5):
        T = [b for b in range(5) if b != m]
        d2, mu = face_qp(Q[m, T], Q[np.ix_(T, T)])
        if mu is None: continue
        if lamhi[m] ** 2 * d2 < 1 / 256 - 1e-12:
            row = np.zeros(NV); const = 0.0
            for i, kq in enumerate(T): row[kk(m, kq)] += mu[i]; const += mu[i]
            for i in range(4):
                for j in range(i + 1, 4): row[kk(T[i], T[j])] -= mu[i] * mu[j]; const -= mu[i] * mu[j]
            rows.append((row, const - (1 / 16) ** 2 / lamhi[m] ** 2))
    return rows
slicelib.eta_rows = eta_rows_fast
def sorted_boxes(w, LR=None):
    LR = np.array([[LMIN, LMAX]] * 5) if LR is None else LR
    grid = np.arange(np.floor(LMIN / w) * w, LMAX + 1e-12, w); boxes = []
    for l0 in grid:
        for l1 in grid[grid >= l0 - 1e-12]:
            for l2 in grid[grid >= l1 - 1e-12]:
                for l3 in grid[grid >= l2 - 1e-12]:
                    lo = np.array([l0, l1, l2, l3, 0.0]); hi = lo + w
                    lo = np.maximum(lo, LMIN); hi = np.minimum(hi, LMAX)
                    lo[:4] = np.maximum(lo[:4], LR[:4, 0]); hi[:4] = np.minimum(hi[:4], LR[:4, 1])
                    if np.any(lo[:4] > hi[:4]): continue
                    lo4 = max(1 - hi[:4].sum(), lo[3], LMIN, LR[4, 0]); hi4 = min(1 - lo[:4].sum(), LMAX, LR[4, 1])
                    if lo4 > hi4: continue
                    lo[4], hi[4] = lo4, hi4; boxes.append((lo, hi))
    return boxes
if __name__ != '__main__': raise ImportError('stop')   # library use only below this line
T0, T1, NB = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]); DIRS = np.load(sys.argv[4]); OUT = sys.argv[5]
LR = np.array([float(v) for v in sys.argv[6].split(',')]).reshape(5, 2) if len(sys.argv) > 6 else np.array([[LMIN, LMAX]] * 5)
w = 2.0 ** -NB
grid = np.arange(np.floor(LMIN / w) * w, LMAX + 1e-12, w)
boxes = []
for l0 in grid:
    for l1 in grid[grid >= l0 - 1e-12]:
        for l2 in grid[grid >= l1 - 1e-12]:
            for l3 in grid[grid >= l2 - 1e-12]:
                lo = np.array([l0, l1, l2, l3, 0.0]); hi = lo + w
                lo = np.maximum(lo, LMIN); hi = np.minimum(hi, LMAX)
                lo[:4] = np.maximum(lo[:4], LR[:4, 0]); hi[:4] = np.minimum(hi[:4], LR[:4, 1])
                if np.any(lo[:4] > hi[:4]): continue
                lo4 = max(1 - hi[:4].sum(), lo[3], LMIN, LR[4, 0]); hi4 = min(1 - lo[:4].sum(), LMAX, LR[4, 1])
                if lo4 > hi4: continue
                lo[4], hi[4] = lo4, hi4; boxes.append((lo, hi))
t0 = time.time(); res = []; nfeas = 0
for bi, (lo, hi) in enumerate(boxes):
    sl = np.zeros(10); sh = np.full(10, 0.85); sl[0] = T0; sh[0] = T1
    S = Slice(sl, sh); S.lo[11:16] = lo; S.hi[11:16] = hi
    ok = S.obbt(rounds=2, idx=list(range(16)))
    if not ok: res.append({'lo': lo, 'hi': hi, 'ok': False}); continue
    nfeas += 1; vals = []
    for c10 in DIRS:
        c = np.zeros(NV); c[:len(c10)] = c10; val, _ = S.lpmax(c); vals.append(val if val is not None else -np.inf)
    res.append({'lo': lo, 'hi': hi, 'ok': True, 'vals': np.array(vals), 'slo': S.lo.copy(), 'shi': S.hi.copy(), 'ncuts': len(S.cuts)})
beta = np.max([r_['vals'] for r_ in res if r_['ok']], 0) if nfeas else None
pickle.dump({'slice': (T0, T1), 'w': w, 'dirs': DIRS, 'beta': beta, 'boxes': res}, open(OUT, 'wb'))
print('slice', T0, T1, 'w', w, 'boxes', len(boxes), 'feasible', nfeas, 't', round(time.time() - t0, 1))
if nfeas: print('beta (first 20 dirs):', np.round(beta[:20], 4).tolist())


