"""Polytope P(B) of a lambda-box (agent dr5).  Same constraints as boxcount.py."""
import itertools, numpy as np
import sys
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR, D0P7
K = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return K[(min(i, j), max(i, j))]
def minsq(lo, hi):
    a, b = 0.0, 1.0
    for _ in range(100):
        t = (a + b) / 2
        if np.clip(t, lo, hi).sum() < 1: a = t
        else: b = t
    return float(np.sum(np.clip((a + b) / 2, lo, hi) ** 2))
def maxsq(lo, hi):
    best = 0.0
    for free in range(5):
        others = [i for i in range(5) if i != free]
        for bits in itertools.product([0, 1], repeat=4):
            v = np.zeros(5)
            for q, i in enumerate(others): v[i] = hi[i] if bits[q] else lo[i]
            v[free] = 1 - v[others].sum()
            if lo[free] - 1e-12 <= v[free] <= hi[free] + 1e-12: best = max(best, float(np.sum(v ** 2)))
    return best
def polytope_box(lo, hi, R0=3/8, R1=0.3795, D0=D0P7, H=1/16):
    A = []; b = []
    for a in range(5):
        cl = np.zeros(11); ch = np.zeros(11)
        for c in range(5):
            if c != a: cl[kk(a, c)] = lo[c]; ch[kk(a, c)] = hi[c]
        cl[10] = 2; A.append(cl); b.append(1 - lo[a])
        ch = -ch; ch[10] = -2; A.append(ch); b.append(-(1 - hi[a]))
    ll = np.zeros(11); hh = np.zeros(11)
    for k, (i, j) in enumerate(PR): ll[k] = lo[i] * lo[j]; hh[k] = hi[i] * hi[j]
    ll[10] = 1; A.append(ll); b.append((1 - minsq(lo, hi)) / 2)
    hh = -hh; hh[10] = -1; A.append(hh); b.append(-(1 - maxsq(lo, hi)) / 2)
    e = np.r_[-np.ones(10), 0]; A.append(e); b.append(-D0)
    ub = [max(0.0, 1 - (H / min(hi[i], hi[j])) ** 2) for i, j in PR]
    bounds = [(0, u) for u in ub] + [(R0, R1)]
    return np.array(A), np.array(b), bounds

