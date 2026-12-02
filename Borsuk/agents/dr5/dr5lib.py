"""dr5lib: helpers for five-contact configurations (agent dr5). Numerical only."""
import numpy as np, json
from itertools import combinations
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
D0P7 = 813717991676 / 2**40   # P7Pow(0.3795, 1/4) simplex size: powd:1/4 cells work whenever sum s <= D0P7
T4INST = [(529/8192, 9/128, 3/32), (1199/16384, 1/16, 17/256), (675/8192, 3/64, 9/128), (1311/16384, 41/1024, 1/16)]
def lam_of(P):
    A = np.vstack([P.T, np.ones(5)]); return np.linalg.solve(A, np.r_[0, 0, 0, 0, 1.0])
def svec(P):
    return np.array([1 - np.sum((P[a] - P[b])**2) for a, b in PR])
_SUBS = [list(cc) for k_ in range(1, 5) for cc in combinations(range(4), k_)]
def dist_conv(p, X):
    best = np.inf
    for S in _SUBS:
        Y = X[S]
        if len(S) == 1: best = min(best, np.sum((p - Y[0])**2)); continue
        B = (Y[1:] - Y[0]).T; cc, *_ = np.linalg.lstsq(B, p - Y[0], rcond=None)
        if np.any(cc < 0) or cc.sum() > 1: continue
        best = min(best, np.sum((p - Y[0] - B @ cc)**2))
    return np.sqrt(best)
def eta(P, lam):
    return np.array([lam[m] * dist_conv(P[m], P[[b for b in range(5) if b != m]]) for m in range(5)])
def H0(r): return min(9/128, np.sqrt(max(r - 25105/67652, 0)))
def covered(P, lam):
    """True if some certified T4h' instance applies directly (DR_note Result 2)."""
    for m in range(5):
        T = [b for b in range(5) if b != m]; PT = P[T]
        sT = sum(1 - np.sum((PT[i] - PT[j])**2) for i in range(4) for j in range(i + 1, 4))
        n = np.linalg.svd(PT[1:] - PT[0])[2][-1]; dist = abs((PT[0] - 0) @ n)
        lm = lam[m]; neg_ok = lm / (2 * (1 - lm))
        for D, Hm, Hp in T4INST:
            if sT <= D and dist <= Hp and (dist <= Hm or dist > neg_ok): return True
    return False
def info(P):
    r = float(np.mean(np.sum(P**2, 1))); lam = lam_of(P); s = svec(P); et = eta(P, lam)
    return dict(r=r, lam=lam, s=s, eta=et, sums=float(s.sum()), lmin=float(lam.min()), cov=covered(P, lam),
                inDR=bool(lam.min() > 183/2000 and et.min() > H0(r) and 3/8 < r < 0.3795))

