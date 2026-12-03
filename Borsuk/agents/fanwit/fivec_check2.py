
# fanwit: off-centre variant for the deep-rest five-contact configurations: sphere S(c0, rho') with the fan apex at c0.
# Conditions (Lemma CS, off-centre form): d_t = |p_t - c0|, qhat_t = (p_t - c0)/d_t, m_t = min_{a != t} <qhat_t, -Q u_a>,
# L_t = m_t (m_t >= 0) or 4 m_t; need  d_t^2 < (10/3) rho'^2  and  d_t^2 + rho'^2 - 2 d_t rho' L_t < (10/3) rho'^2  for all t,
# every contact strictly inside its own cell (apex c0), |c0| + rho' < sqrt(R) (sphere strictly inside the circumball) and
# d_t + rho' <= 1 (diameter).  Search over (c0, Q); certificate with rational c0, rho', Cayley Q in interval arithmetic.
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

def evalm(c0, Q, Pf, r):
    D = Pf - c0[None,:]; d = np.linalg.norm(D,axis=1); qh = D/d[:,None]
    rho = min(1 - d.max(), math.sqrt(r) - np.linalg.norm(c0)) - 1e-9
    if rho <= 0: return -9, rho
    V = U @ Q.T
    out = 9
    for t in range(5):
        dots = qh[t] @ V.T
        m = min(-dots[a] for a in range(5) if a != t); L = m if m >= 0 else 4*m
        kap = (d[t]**2 - 7/3*rho*rho)/(2*d[t]*rho)
        own = dots[t] - max(dots[a] for a in range(5) if a != t)
        out = min(out, L - kap, own, (10/3)*rho*rho - d[t]**2)
    return out, rho

def load(fn):
    d = json.load(open(fn)); return [[Fr(x) for x in p] for p in d['contacts']], Fr(d['R'])
names = sys.argv[1:] or ['certx_pow_drq03705.json','certx_pow_drq03705b.json','certx_pow_fr037.json','conf_drq0371.json']
rng = np.random.default_rng(1)
for nm in names:
    P, R = load('../open5/kkm/'+nm); Pf = np.array([[float(x) for x in p] for p in P]); r = float(R)
    best = (-9, None)
    for st in range(60):
        c0 = rng.normal(0, 0.08, 4) if st else np.zeros(4)
        D = Pf - c0; qh = D/np.linalg.norm(D,axis=1,keepdims=True)
        W,_,Vt = np.linalg.svd(qh.T @ U); S0 = W @ Vt
        f = lambda z: -evalm(z[:4], cayley(z[4:], S0), Pf, r)[0]
        z0 = np.concatenate([c0, np.zeros(6)])
        rr = minimize(f, z0, method='Nelder-Mead', options={'maxfev':6000,'xatol':1e-10,'fatol':1e-12})
        rr = minimize(f, rr.x, method='Nelder-Mead', options={'maxfev':6000,'xatol':1e-10,'fatol':1e-12})
        if -rr.fun > best[0]: best = (-rr.fun, (rr.x, S0))
    mg, (z, S0) = best
    c0 = z[:4]; Q = cayley(z[4:], S0); _, rho = evalm(c0, Q, Pf, r)
    msg = '%-26s r=%.5f best margin %.5f  rho=%.5f level=%.5f |c0|=%.4f' % (nm, r, mg, rho, rho*math.sqrt(10/3), np.linalg.norm(c0))
    if mg > 1e-5:
        # certificate: rational c0, rational rho' slightly below, rational Cayley Q
        c0r = [Fr(x).limit_denominator(10**8) for x in c0]
        detQ = np.linalg.det(Q); J = np.diag([1,1,1,-1.0]) if detQ < 0 else np.eye(4); C = J @ Q
        I = np.eye(4); A = np.linalg.solve(I + C, I - C); A = (A - A.T)/2
        Ar = [[Fr(A[i,j]).limit_denominator(10**9) if i<j else Fr(0) for j in range(4)] for i in range(4)]
        for i in range(4):
            for j in range(i): Ar[i][j] = -Ar[j][i]
        Ai = iv.matrix([[iv.mpf(Ar[i][j].numerator)/Ar[i][j].denominator for j in range(4)] for i in range(4)])
        Ii = iv.matrix([[1 if i==j else 0 for j in range(4)] for i in range(4)])
        Qi = iv.matrix([[J[i,j] for j in range(4)] for i in range(4)]) * ((Ii - Ai) * iv.inverse(Ii + Ai))
        ok = True
        c0i = [iv.mpf(x.numerator)/x.denominator for x in c0r]
        # rho' := 1 - max_t |p_t - c0| exactly (interval enclosure), so that diam K = 1 exactly
        dl = []
        for t in range(5):
            p = [iv.mpf(x.numerator)/x.denominator for x in P[t]]
            dl.append(iv.sqrt(sum((p[i]-c0i[i])**2 for i in range(4))))
        dmax = dl[0]
        for x in dl[1:]: dmax = iv.mpf([max(dmax.a, x.a), max(dmax.b, x.b)])
        rhoi = 1 - dmax
        rhor = 'interval [%s, %s] = 1 - max_t |p_t - c0|' % (mpmath.nstr(mpmath.mpf(rhoi.a),12), mpmath.nstr(mpmath.mpf(rhoi.b),12))
        Ri = iv.mpf(R.numerator)/R.denominator
        if not ((iv.sqrt(Ri) - iv.sqrt(sum(x*x for x in c0i)) - rhoi).a > 0): ok = False
        v = [[sum(Qi[i,k]*Uiv[s_][k] for k in range(4)) for i in range(4)] for s_ in range(5)]
        minval = None
        for t in range(5):
            p = [iv.mpf(x.numerator)/x.denominator for x in P[t]]
            D = [p[i]-c0i[i] for i in range(4)]; d = iv.sqrt(sum(x*x for x in D)); qh = [x/d for x in D]
            if not ((1 - d - rhoi).a >= -1e-50): ok = False   # equality for the farthest contact (diam K = 1)
            if not ((iv.mpf(10)/3*rhoi*rhoi - d*d).a > 0): ok = False
            dots = [sum(qh[i]*v[s_][i] for i in range(4)) for s_ in range(5)]
            m_lo = min((-dots[a]).a for a in range(5) if a != t); L = m_lo if m_lo >= 0 else 4*m_lo
            kap = (d*d - iv.mpf(7)/3*rhoi*rhoi)/(2*d*rhoi)
            if not (L > kap.b): ok = False
            for a in range(5):
                if a != t and not ((dots[t]-dots[a]).a > 0): ok = False
            val = mpmath.mpf((L - kap.b).a); minval = val if minval is None else min(minval, val)
        msg += ' ; interval certificate %s (min L-kappa >= %.5f), c0 = %s, rho = %s' % ('PASS' if ok else 'FAIL', float(minval), [str(x) for x in c0r], str(rhor))
    print(msg, flush=True)

