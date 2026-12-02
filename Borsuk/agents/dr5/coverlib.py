"""coverlib: McCormick LP relaxation of the five-contact configurations with sorted lambda in a box (agent dr5; float LP, numerical).
Variables v = [s(10), r, lam(5), z(20)], z[a,b] = lam_b * s_ab for ordered pairs a != b (index 4a + (b - (b > a))).
Exact linear constraints: sum_b z[a,b] = 1 - 2r - lam_a (identity), sum lam = 1.  McCormick envelopes for z on lam_b in [lo_b, hi_b],
s_ab in [0, smax_ab].  Pair bound s_ab <= 1 - (H/min(lam_a, lam_b))^2 via lam <= hi.  Optional PSD cuts on G(s, r), eta-cuts.
sum s >= D0P7 (region R'), r in [3/8, R1]."""
import numpy as np, itertools
from scipy.optimize import linprog
import sys
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR, D0P7
KI = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return KI[(min(i, j), max(i, j))]
NV = 36
def zi(a, b): return 16 + 4 * a + (b - (b > a))
def build(lo, hi, R0=3/8, R1=0.3795, D0=D0P7, H=1/16, smax=None, extra=None):
    Aub = []; bub = []; Aeq = []; beq = []
    if smax is None: smax = np.array([max(0.0, 1 - (H / min(hi[i], hi[j])) ** 2) for i, j in PR])
    for a in range(5):
        row = np.zeros(NV)
        for b in range(5):
            if b != a: row[zi(a, b)] = 1
        row[10] = 2; row[11 + a] = 1; Aeq.append(row); beq.append(1.0)
    row = np.zeros(NV); row[11:16] = 1; Aeq.append(row); beq.append(1.0)
    for a in range(5):
        for b in range(5):
            if b == a: continue
            k = kk(a, b); Z = zi(a, b); L = 11 + b; sl, sh = 0.0, smax[k]; ll, lh = lo[b], hi[b]
            # z >= ll s + lam sl - ll sl ; z >= lh s + lam sh - lh sh ; z <= lh s + lam sl - lh sl ; z <= ll s + lam sh - ll sh
            r1 = np.zeros(NV); r1[k] = ll; r1[L] = sl; r1[Z] = -1; Aub.append(r1); bub.append(ll * sl)
            r2 = np.zeros(NV); r2[k] = lh; r2[L] = sh; r2[Z] = -1; Aub.append(r2); bub.append(lh * sh)
            r3 = np.zeros(NV); r3[k] = -lh; r3[L] = -sl; r3[Z] = 1; Aub.append(r3); bub.append(-lh * sl)
            r4 = np.zeros(NV); r4[k] = -ll; r4[L] = -sh; r4[Z] = 1; Aub.append(r4); bub.append(-ll * sh)
    row = np.zeros(NV); row[:10] = -1; Aub.append(row); bub.append(-D0)
    # sorted lambda
    for a in range(4):
        row = np.zeros(NV); row[11 + a] = 1; row[12 + a] = -1; Aub.append(row); bub.append(0.0)
    if extra is not None:
        for row, rhs in extra: Aub.append(row); bub.append(rhs)
    bounds = [(0, smax[k]) for k in range(10)] + [(R0, R1)] + [(lo[a], hi[a]) for a in range(5)] + [(None, None)] * 20
    return np.array(Aub), np.array(bub), np.array(Aeq), np.array(beq), bounds
def Gmat(v):
    s = v[:10]; r = v[10]; G = np.full((5, 5), r)
    for k, (a, b) in enumerate(PR): G[a, b] = G[b, a] = r - (1 - s[k]) / 2
    return G
def psd_row(vec):
    row = np.zeros(NV)
    for k, (a, b) in enumerate(PR): row[k] = -vec[a] * vec[b]
    row[10] = -np.sum(vec) ** 2
    return row, -sum(vec[a] * vec[b] for a, b in PR)
class Relax:
    def __init__(s, lo, hi, **kw):
        s.lo = np.asarray(lo, float); s.hi = np.asarray(hi, float)
        s.Aub, s.bub, s.Aeq, s.beq, s.bounds = build(s.lo, s.hi, **kw)
    def lpmax(s, c, psd=True, maxcuts=80):
        """max c.v over the relaxation (c over NV vars); PSD cuts added lazily.  Returns (val, v) or (None, None) if infeasible."""
        for it in range(maxcuts):
            res = linprog(-c, A_ub=s.Aub, b_ub=s.bub, A_eq=s.Aeq, b_eq=s.beq, bounds=s.bounds, method='highs')
            if res.status != 0: return None, None
            v = res.x
            if not psd: return -res.fun, v
            w, V = np.linalg.eigh(Gmat(v))
            if w[0] >= -1e-10: return -res.fun, v
            row, rhs = psd_row(V[:, 0]); s.Aub = np.vstack([s.Aub, row]); s.bub = np.r_[s.bub, rhs]
        return -res.fun, v

