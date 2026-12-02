"""covlib: helpers for the R' cover (agent dr5): exact-face QP for eta cuts, sorted lambda boxes."""
import numpy as np
import sys
sys.path.insert(0, 'Borsuk/agents/dr5')
import slicelib
from slicelib import PR, kk, NV, LMIN, LMAX, HETA
def face_qp(qm, QT, iters=60):
    """approx min over mu in the simplex of f(mu) = mu.qm - 1/2 mu' QT mu (Frank-Wolfe, exact line search); any mu gives a valid cut."""
    mu = np.zeros(4); mu[int(np.argmin(qm))] = 1.0
    for it in range(iters):
        g = qm - QT @ mu; j = int(np.argmin(g)); dvec = -mu.copy(); dvec[j] += 1.0
        gd = g @ dvec
        if gd > -1e-13: break
        curv = -dvec @ QT @ dvec
        t = 1.0 if curv <= 0 else min(1.0, -gd / curv)
        mu = mu + t * dvec
    return float(mu @ qm - 0.5 * mu @ QT @ mu), mu
def face_qp_exact(qm, QT):
    """min over mu in the simplex of f(mu) = mu.qm - 1/2 mu' QT mu by face enumeration (any mu gives a valid cut)."""
    best = (np.inf, None)
    for mask in range(1, 16):
        S_ = [i for i in range(4) if mask >> i & 1]; n = len(S_)
        if n == 1: mu = np.zeros(4); mu[S_[0]] = 1; f = mu @ qm - 0.5 * mu @ QT @ mu
        else:
            H = -QT[np.ix_(S_, S_)]; g = qm[S_]
            K = np.zeros((n + 1, n + 1)); K[:n, :n] = H; K[:n, n] = 1; K[n, :n] = 1
            try: sol = np.linalg.solve(K, np.r_[-g, 1.0])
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
        if lamhi[m] ** 2 * d2 < HETA ** 2 - 1e-12:
            mu = np.round(mu * 2**20) / 2**20; mu[np.argmax(mu)] += 1 - mu.sum()     # dyadic, exact sum 1
            if np.any(mu < 0): continue
            row = np.zeros(NV); const = 0.0
            for i, kq in enumerate(T): row[kk(m, kq)] += mu[i]; const += mu[i]
            for i in range(4):
                for j in range(i + 1, 4): row[kk(T[i], T[j])] -= mu[i] * mu[j]; const -= mu[i] * mu[j]
            rows.append((row, const - HETA ** 2 / lamhi[m] ** 2))
    return rows
slicelib.eta_rows = eta_rows_fast
def sorted_boxes(w, LR=None):
    LR = np.array([[LMIN, LMAX]] * 5) if LR is None else np.asarray(LR)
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



