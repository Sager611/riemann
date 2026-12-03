
# fanwit: non-attainment construction K_rho = contacts U S_rho (rho = 1 - sqrt r) at five-contact configurations (open5's exact
# PowK configurations, low5 originals).  Sufficient condition (proved in NW.md, Lemma CS): a rotation Q with, for every contact t and every
# a != t, L_t > kappa(r), where m_t = min_a <p_t/|p_t|, -Q u_a>, L_t = m_t (m_t >= 0) or 4 m_t (m_t < 0),
# kappa(r) = (r - (7/3) rho^2) / (2 sqrt(r) rho); plus every contact strictly inside its own cell.
# Search: Procrustes start + Nelder-Mead over Cayley parameters; certificate: rational Cayley Q (exactly orthogonal) checked in mpmath
# interval arithmetic (outward rounding, 60 digits).
import json, glob, math, sys, os
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
import mpmath
from mpmath import iv
iv.dps = 60

def simplex_np():
    E = np.eye(5) - 0.2*np.ones((5,5))
    H = np.array([[1/math.sqrt(k*(k+1))]*k + [-k/math.sqrt(k*(k+1))] + [0]*(4-k) for k in range(1,5)]).T
    return (E @ H) * math.sqrt(5)/2
U = simplex_np()
def simplex_iv():
    rows=[]
    for t in range(5):
        row=[]
        for k in range(1,5):
            col = [iv.mpf(1)/iv.sqrt(k*(k+1))]*k + [-iv.mpf(k)/iv.sqrt(k*(k+1))] + [iv.mpf(0)]*(4-k)
            e = [(-iv.mpf(1)/5) for _ in range(5)]; e[t] = iv.mpf(4)/5
            row.append(sum(e[j]*col[j] for j in range(5)) * iv.sqrt(5)/2)
        rows.append(row)
    return rows
Uiv = simplex_iv()

def skew(a):
    A = np.zeros((4,4)); k=0
    for i in range(4):
        for j in range(i+1,4): A[i,j]=a[k]; A[j,i]=-a[k]; k+=1
    return A
def cayley(a, S0):
    A = skew(a); I = np.eye(4)
    return S0 @ (I - A) @ np.linalg.inv(I + A)

def margin(Q, Ph, kap):
    V = U @ Q.T          # v_t = Q u_t (rows)
    out = 1e9
    for t in range(5):
        dots = Ph[t] @ V.T
        m = min(-dots[a] for a in range(5) if a != t)
        L = m if m >= 0 else 4*m
        own = dots[t] - max(dots[a] for a in range(5) if a != t)
        out = min(out, L - kap, own)
    return out

def load(fn):
    d = json.load(open(fn))
    P = [[Fr(x) for x in p] for p in d['contacts']]
    R = Fr(d['R'])
    return P, R

files = sorted(glob.glob('../open5/kkm/certx_pow_*.json')) + ['../open5/kkm/conf_drq0371.json']
rng = np.random.default_rng(0)
res = []
for fn in files:
    P, R = load(fn)
    Pf = np.array([[float(x) for x in p] for p in P]); r = float(R)
    Ph = Pf/np.linalg.norm(Pf,axis=1,keepdims=True)
    rho = 1 - math.sqrt(r); kap = (r - 7/3*rho*rho)/(2*math.sqrt(r)*rho)
    # Procrustes: rotation S0 minimising sum |S0 u_t - ph_t|^2 over O(4)
    M = Ph.T @ U
    W, _, Vt = np.linalg.svd(M); S0 = W @ Vt
    best = (margin(S0, Ph, kap), np.zeros(6))
    for st in range(40):
        a0 = np.zeros(6) if st == 0 else rng.normal(0, 0.15, 6)
        f = lambda a: -margin(cayley(a, S0), Ph, kap)
        rr = minimize(f, a0, method='Nelder-Mead', options={'maxfev':4000,'xatol':1e-9,'fatol':1e-11})
        if -rr.fun > best[0]: best = (-rr.fun, rr.x)
    mg, a = best
    status = 'float margin %.5f' % mg
    cert = False
    if mg > 1e-4:
        # rational Cayley parameters and exact-orthogonal Q; certify in interval arithmetic
        S0r = None
        # make S0 exactly orthogonal too: use Cayley of S0 itself is not possible in general; instead compose rational Cayley(Q_total)
        Qt = cayley(a, S0)
        detQ = np.linalg.det(Qt)
        J = np.diag([1,1,1,-1.0]) if detQ < 0 else np.eye(4)   # Qt = J * C, C in SO(4) without eigenvalue -1 (generic)
        C = J @ Qt
        I = np.eye(4); A = np.linalg.solve(I + C, I - C)          # C = (I - A)(I + A)^{-1}
        A = (A - A.T)/2
        Ar = [[Fr(A[i,j]).limit_denominator(10**9) for j in range(4)] for i in range(4)]
        for i in range(4):
            Ar[i][i] = Fr(0)
            for j in range(i): Ar[i][j] = -Ar[j][i]
        Ai = iv.matrix([[iv.mpf(Ar[i][j].numerator)/Ar[i][j].denominator for j in range(4)] for i in range(4)])
        Ii = iv.matrix([[1 if i==j else 0 for j in range(4)] for i in range(4)])
        Ci = (Ii - Ai) * iv.inverse(Ii + Ai)
        Ji = iv.matrix([[ (J[i,j]) for j in range(4)] for i in range(4)])
        Qi = Ji * Ci
        ok = True; minL = None
        rI = iv.mpf(R.numerator)/R.denominator
        rhoI = 1 - iv.sqrt(rI); kapI = (rI - iv.mpf(7)/3*rhoI*rhoI)/(2*iv.sqrt(rI)*rhoI)
        for t in range(5):
            p = [iv.mpf(x.numerator)/x.denominator for x in P[t]]
            nrm = iv.sqrt(sum(pp*pp for pp in p))
            ph = [pp/nrm for pp in p]
            v = []
            for s_ in range(5):
                vs = [sum(Qi[i,k]*Uiv[s_][k] for k in range(4)) for i in range(4)]
                v.append(vs)
            dots = [sum(ph[i]*v[s_][i] for i in range(4)) for s_ in range(5)]
            m_lo = min((-dots[a_]).a for a_ in range(5) if a_ != t)    # lower endpoint of min generator value
            L_lo = m_lo if m_lo >= 0 else 4*m_lo
            if not (L_lo > kapI.b): ok = False
            for a_ in range(5):
                if a_ != t and not ((dots[t] - dots[a_]).a > 0): ok = False
            minL = L_lo if minL is None else min(minL, L_lo)
        cert = ok
        status += ' ; interval certificate %s (min L - kappa >= %.5f)' % ('PASS' if ok else 'FAIL', float(mpmath.mpf((minL - kapI.b).a)))
    name = os.path.basename(fn)
    lvl = rho*math.sqrt(10/3)
    print('%-28s r=%.6f kappa=%+.4f level=%.5f : %s' % (name, r, kap, lvl, status), flush=True)
    res.append((name, r, mg, cert))
print('certified:', sum(1 for x in res if x[3]), 'of', len(res))

