"""slicelib: McCormick relaxation of R' (sorted labelling) on an s-slice, with OBBT, PSD and eta cuts (agent dr5; float, numerical).
Variables v (NV = 36): s(10) r lam(5) z(20), z[a,b] = lam_b s_ab.  Identities sum_b z[a,b] + 2r + lam_a = 1 exact; McCormick on z
with the current bounds of (lam_b, s_ab); lam sorted, sum 1, in [183/2000, 1/4]; r in [3/8, R1]; sum s >= D0P7; slice bounds on s;
PSD cuts v'G(s,r)v >= 0; eta cuts |p_m - y_mu|^2 >= 1/(256 lamhi_m^2); pair bound s_ab <= 1 - (1/16)^2/min(lamhi_a, lamhi_b)^2."""
import numpy as np
from scipy.optimize import linprog, minimize
import sys
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR, D0P7
KI = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return KI[(min(i, j), max(i, j))]
NV = 36
def zi(a, b): return 16 + 4 * a + (b - (b > a))
import os
BAND = os.environ.get('DR5_BAND', 'A')
HETA = 1 / 16
if BAND == 'A': LMIN, LMAX, RLO, RHI = 183 / 2000, 0.25, 3/8, 0.3795
elif BAND == 'B': LMIN, LMAX, RLO, RHI = 2 / 27, 0.25, 50351 / 135868 + 1 / 256, 3/8     # band B: 0.374494.. <= r <= 3/8, Lemma R', Lemma P (b)
elif BAND == 'C': LMIN, LMAX, RLO, RHI, HETA = 2 / 27, 0.25, 3727 / 10000, 50351 / 135868 + 1 / 256, 3 / 64   # band C: Lemma R', Lemma P (c)
elif BAND == 'D1': LMIN, LMAX, RLO, RHI, HETA = 55 / 1000, 0.25, 3715 / 10000, 3727 / 10000, 37 / 1000      # band D1: lam* >= 0.055, H >= 0.037
else: raise ValueError(BAND)
if BAND != 'A': LMAX = float(np.ceil((1 - 2 * RLO) * 2**30) / 2**30)    # (V2) lam_a <= 1 - 2r; > 1/4 below 3/8
def Gmat(v):
    s = v[:10]; r = v[10]; G = np.full((5, 5), r)
    for k, (a, b) in enumerate(PR): G[a, b] = G[b, a] = r - (1 - s[k]) / 2
    return G
def psd_row(vec):
    row = np.zeros(NV)
    for k, (a, b) in enumerate(PR): row[k] = -vec[a] * vec[b]
    row[10] = -np.sum(vec) ** 2
    return row, -sum(vec[a] * vec[b] for a, b in PR)
def eta_rows(v, lamhi):
    s = v[:10]; q = 1 - s; Q = np.zeros((5, 5)); rows = []
    for k_, (a, b) in enumerate(PR): Q[a, b] = Q[b, a] = q[k_]
    for m in range(5):
        T = [b for b in range(5) if b != m]
        f = lambda mu: mu @ Q[m, T] - 0.5 * mu @ Q[np.ix_(T, T)] @ mu
        best = None
        for st in [np.full(4, .25), np.eye(4)[int(np.argmin(Q[m, T]))]]:
            r_ = minimize(f, st, method='SLSQP', bounds=[(0, 1)] * 4, constraints=[{'type': 'eq', 'fun': lambda mu: mu.sum() - 1}])
            if best is None or r_.fun < best.fun: best = r_
        mu = np.clip(best.x, 0, None); mu /= mu.sum(); d2 = f(mu)
        if lamhi[m] ** 2 * d2 < 1 / 256 - 1e-12:
            row = np.zeros(NV); const = 0.0
            for i, kq in enumerate(T): row[kk(m, kq)] += mu[i]; const += mu[i]
            for i in range(4):
                for j in range(i + 1, 4): row[kk(T[i], T[j])] -= mu[i] * mu[j]; const -= mu[i] * mu[j]
            rows.append((row, const - (1 / 16) ** 2 / lamhi[m] ** 2))
    return rows
class Slice:
    def __init__(s, sl, sh, R1=None, D0=D0P7, label='sorted'):
        """sl, sh: initial s bounds (10); lam bounds start at [LMIN, LMAX]; r in [RLO, RHI] (band)."""
        R1 = RHI if R1 is None else R1
        s.lo = np.r_[np.asarray(sl, float), RLO, np.full(5, LMIN)]; s.hi = np.r_[np.asarray(sh, float), R1, np.full(5, LMAX)]
        s.D0 = D0; s.cuts = []; s.label = label   # persistent valid cuts (row, rhs)
    def mats(s):
        lo, hi = s.lo, s.hi; Aub = []; bub = []; Aeq = []; beq = []
        for a in range(5):
            row = np.zeros(NV)
            for b in range(5):
                if b != a: row[zi(a, b)] = 1
            row[10] = 2; row[11 + a] = 1; Aeq.append(row); beq.append(1.0)
        row = np.zeros(NV); row[11:16] = 1; Aeq.append(row); beq.append(1.0)
        for a in range(5):
            for b in range(5):
                if b == a: continue
                k = kk(a, b); Z = zi(a, b); L = 11 + b; sl, sh = lo[k], hi[k]; ll, lh = lo[L], hi[L]
                r1 = np.zeros(NV); r1[k] = ll; r1[L] = sl; r1[Z] = -1; Aub.append(r1); bub.append(ll * sl)
                r2 = np.zeros(NV); r2[k] = lh; r2[L] = sh; r2[Z] = -1; Aub.append(r2); bub.append(lh * sh)
                r3 = np.zeros(NV); r3[k] = -lh; r3[L] = -sl; r3[Z] = 1; Aub.append(r3); bub.append(-lh * sl)
                r4 = np.zeros(NV); r4[k] = -ll; r4[L] = -sh; r4[Z] = 1; Aub.append(r4); bub.append(-ll * sh)
        row = np.zeros(NV); row[:10] = -1; Aub.append(row); bub.append(-s.D0)
        if s.label == 'sorted':
            for a in range(4):
                row = np.zeros(NV); row[11 + a] = 1; row[12 + a] = -1; Aub.append(row); bub.append(0.0)
        else:   # max-defect labelling: s_01 >= s_k; symmetry breaking lam_0 <= lam_1, lam_2 <= lam_3 <= lam_4
            for k in range(1, 10):
                row = np.zeros(NV); row[k] = 1; row[0] = -1; Aub.append(row); bub.append(0.0)
            for a, b in ((0, 1), (2, 3), (3, 4)):
                row = np.zeros(NV); row[11 + a] = 1; row[11 + b] = -1; Aub.append(row); bub.append(0.0)
        for row, rhs in s.cuts: Aub.append(row); bub.append(rhs)
        bounds = [(lo[k], hi[k]) for k in range(16)] + [(None, None)] * 20
        return np.array(Aub), np.array(bub), np.array(Aeq), np.array(beq), bounds
    def pairbound(s):
        lamhi = s.hi[11:16]
        for k, (a, b) in enumerate(PR): s.hi[k] = min(s.hi[k], max(0.0, 1 - HETA ** 2 / min(lamhi[a], lamhi[b]) ** 2))
    def lpmax(s, c, cuts=True, maxit=40):
        for it in range(maxit):
            Aub, bub, Aeq, beq, bounds = s.mats()
            res = linprog(-c, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq, bounds=bounds, method='highs')
            if res.status != 0: return None, None
            v = res.x
            if not cuts: return -res.fun, v
            added = 0
            w, V = np.linalg.eigh(Gmat(v))
            if w[0] < -1e-10: s.cuts.append(psd_row(V[:, 0])); added += 1
            for row, rhs in eta_rows(v, s.hi[11:16]): s.cuts.append((row, rhs)); added += 1
            if added == 0: return -res.fun, v
        return -res.fun, v
    def obbt(s, rounds=3, idx=None):
        idx = list(range(16)) if idx is None else idx
        for rd in range(rounds):
            old = np.r_[s.lo[:16], s.hi[:16]].copy(); s.pairbound()
            for k in idx:
                c = np.zeros(NV); c[k] = 1
                v1, _ = s.lpmax(c)
                if v1 is None: return False
                c[k] = -1; v2, _ = s.lpmax(c)
                if v2 is None: return False
                s.hi[k] = min(s.hi[k], v1 + 1e-12); s.lo[k] = max(s.lo[k], -v2 - 1e-12)
            if np.max(np.abs(np.r_[s.lo[:16], s.hi[:16]] - old)) < 1e-5: break
        return True






