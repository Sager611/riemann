"""Independent exact verifier for Theorem B''' certificates (out/thmB3_certs.json), standard library only.
Each record: interval [tb, ta] (rationals, tb < ta < 0) and rationals d_1..d_K.  Checks, in exact arithmetic:
  (0) intervals chain: ta of the first is > -1/sqrt(6) (ta^2 < 1/6), consecutive records share endpoints;
  (1) d_k >= 0;
  (2) g(x) = sum_k d_k U_k(x)/(k+1) < 0 on [tb, s(tb)],  s(t) = (1 - T2)/(1 + T2), T2 = (1-t^2)(1+2t)/(t^2(3+2t));
  (3) g(1) + 6 g(x) < 0 on [tb, ta].
Negativity on an interval: all Bernstein coefficients < 0, else bisect (exact; depth <= 16).
Usage: python3 lp_verify.py out/thmB3_certs.json          (s = s(tb), first ta > -1/sqrt 6, final tb = -4323/10000)
       python3 lp_verify.py out/C60_certs.json 1/2      (fixed s = 1/2; first ta = -43/100, final tb = -6667/10000)
Exit status 0 iff ALL OK."""
import sys, json
from fractions import Fraction as Fr
from math import comb
recs = json.load(open(sys.argv[1])); SFIX = Fr(sys.argv[2]) if len(sys.argv) > 2 else None
START, END = (Fr(-43, 100), Fr(-6667, 10000)) if SFIX is not None else (None, Fr(-4323, 10000))
def s_of(t):
    if SFIX is not None: return SFIX
    T2 = (1 - t * t) * (1 + 2 * t) / (t * t * (3 + 2 * t)); return (1 - T2) / (1 + T2)
def cheb_U(K):
    U = [[Fr(1)], [Fr(0), Fr(2)]]
    for k in range(2, K + 1):
        a = [Fr(0)] + [2 * c for c in U[k - 1]]; b = U[k - 2] + [Fr(0)] * (len(a) - len(U[k - 2]))
        U.append([x - y for x, y in zip(a, b)])
    return U
def ev(c, x):
    r = Fr(0)
    for a in reversed(c): r = r * x + a
    return r
def bern(c, lo, hi):
    n = len(c) - 1; w = hi - lo; q = [Fr(0)] * (n + 1)
    for i, a in enumerate(c):
        if a:
            for j in range(i + 1): q[j] += a * comb(i, j) * lo ** (i - j) * w ** j
    return [sum(Fr(comb(j, k), comb(n, k)) * q[k] for k in range(j + 1)) for j in range(n + 1)]
def neg_on(c, lo, hi, depth=0):
    b = bern(c, lo, hi)
    if max(b) < 0: return True
    if b[0] >= 0 or b[-1] >= 0 or depth >= 16: return False
    m = (lo + hi) / 2; return neg_on(c, lo, m, depth + 1) and neg_on(c, m, hi, depth + 1)
ok = len(recs) > 0; prev = None
for i, r in enumerate(recs):
    tb, ta = Fr(r['tb']), Fr(r['ta']); d = [Fr(x) for x in r['d']]; K = len(d); U = cheb_U(K)
    if i == 0: ok &= (ta < 0 and (ta * ta < Fr(1, 6) if SFIX is None else ta == START))
    else: ok &= (ta == prev)
    prev = tb; ok &= (tb < ta < 0 and (SFIX is not None or tb > Fr(-1, 2))) and all(x >= 0 for x in d)
    c = [Fr(0)] * (K + 1)
    for k in range(1, K + 1):
        for j, u in enumerate(U[k]): c[j] += d[k - 1] * u / (k + 1)
    s = s_of(tb); ok &= (Fr(-1) < tb < s < 1); c1 = neg_on(c, tb, s)
    h = [6 * a for a in c]; h[0] += ev(c, Fr(1)); c2 = neg_on(h, tb, ta)
    ok &= c1 and c2
    print(r['tb'], r['ta'], 'deg', K, 's(tb)=%.6f' % float(s), 'C1', c1, 'C2', c2, flush=True)
ok &= (prev == END)
print('ALL OK' if ok else 'FAILED', 'final tb =', prev, '=', float(prev))
sys.exit(0 if ok else 1)
