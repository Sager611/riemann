"""Cover polytope Q for R' (sorted labelling) via lambda-box LP relaxations (agent dr5; numerical, float LP).
Usage: coverQ.py NBITS DIRS.npy OUT.npz [ETA]"""
import sys, time, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from coverlib import *
NB = int(sys.argv[1]); DIRS = np.load(sys.argv[2]); OUT = sys.argv[3]; ETA = len(sys.argv) > 4 and sys.argv[4] == '1'
w = 2.0 ** -NB; LMIN = 183 / 2000; LMAX = 0.25
from scipy.optimize import minimize
def eta_cuts(R, v):
    """add eta cuts lam_m^2 |p_m - y_mu|^2 >= 1/256 (relaxed with lam_m <= hi_m) at the LP point v; returns number added."""
    s = v[:10]; lam = v[11:16]; q = 1 - s; Q = np.zeros((5, 5))
    for k, (a, b) in enumerate(PR): Q[a, b] = Q[b, a] = q[k]
    added = 0
    for m in range(5):
        T = [b for b in range(5) if b != m]
        f = lambda mu: mu @ Q[m, T] - 0.5 * mu @ Q[np.ix_(T, T)] @ mu
        cons = [{'type': 'eq', 'fun': lambda mu: mu.sum() - 1}]
        best = None
        for st in [np.full(4, .25)] + [np.eye(4)[i] for i in range(4)]:
            r_ = minimize(f, st, method='SLSQP', bounds=[(0, 1)] * 4, constraints=cons)
            if best is None or r_.fun < best.fun: best = r_
        mu = np.clip(best.x, 0, None); mu /= mu.sum(); d2 = f(mu)
        if R.hi[m] ** 2 * d2 < 1 / 256 - 1e-12:
            # cut: sum_k mu_k q_mk - sum_{k<l} mu_k mu_l q_kl >= (1/16)^2 / hi_m^2 ;  q = 1 - s
            row = np.zeros(NV); const = 0.0
            for i, kq in enumerate(T):
                row[kk(m, kq)] += mu[i]; const += mu[i]          # mu_k (1 - s_mk) -> const mu_k, coef -mu_k on s
            for i in range(4):
                for j in range(i + 1, 4):
                    row[kk(T[i], T[j])] -= mu[i] * mu[j]; const -= mu[i] * mu[j]
            # const - row.s >= c0  <=>  row.s <= const - c0
            R.Aub = np.vstack([R.Aub, row]); R.bub = np.r_[R.bub, const - (1 / 16) ** 2 / R.hi[m] ** 2]; added += 1
    return added
def lpmax_all(R, c):
    for it in range(30):
        val, v = R.lpmax(c)
        if val is None: return None, None
        if not ETA or eta_cuts(R, v) == 0: return val, v
    return val, v
grid = np.arange(np.floor(LMIN / w) * w, LMAX + 1e-12, w)
boxes = []
for l0 in grid:
    for l1 in grid[grid >= l0 - 1e-12]:
        for l2 in grid[grid >= l1 - 1e-12]:
            for l3 in grid[grid >= l2 - 1e-12]:
                lo = np.array([l0, l1, l2, l3, 0.0]); hi = lo + w
                lo = np.maximum(lo, LMIN); hi = np.minimum(hi, LMAX)
                if np.any(lo[:4] > hi[:4]): continue
                lo4 = max(1 - hi[:4].sum(), lo[3], LMIN); hi4 = min(1 - lo[:4].sum(), LMAX)
                if lo4 > hi4: continue
                lo[4], hi[4] = lo4, hi4; boxes.append((lo, hi))
t0 = time.time(); feas = []; vals = []
for lo, hi in boxes:
    R = Relax(lo, hi)
    c = np.zeros(NV); c[0] = 1
    v0, _ = lpmax_all(R, c)
    if v0 is None: continue
    row = []
    for d in DIRS:
        c = np.zeros(NV); c[:len(d)] = d
        val, _ = lpmax_all(R, c); row.append(val if val is not None else -np.inf)
    feas.append(np.r_[lo, hi]); vals.append(row)
feas = np.array(feas); vals = np.array(vals)
np.savez(OUT, boxes=feas, vals=vals, dirs=DIRS)
print('w', w, 'boxes', len(boxes), 'feasible', len(feas), 'time', round(time.time() - t0, 1))
print('beta per dir:', np.round(vals.max(0), 4).tolist())

