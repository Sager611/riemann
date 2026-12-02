"""Independent exact verifier for the LP certificates of Theorem B''' (out/thmB3_certs.json), Proposition C60
(out/C60_certs.json) and Theorem B'''' (out/thmB4_certs.json); standard library only.
Each record: interval [tb, ta] (rationals, tb < ta < 0), rationals d_1..d_K >= 0 and d0 (default 0).
g(x) = d0 + sum_k d_k U_k(x)/(k+1).  Checks, in exact arithmetic:
  (0) records chain from the start value down to the end value (consecutive records share endpoints);
  (1) d_k >= 0, -1 < tb < s < 1;
  (2) g(x) < 0 on [tb, s]  with s = s(tb) = (1 - T2)/(1 + T2), T2 = (1-t^2)(1+2t)/(t^2(3+2t))  (or s fixed);
  (3) g(1) + 6 g(x) < NMAX on [tb, ta]  (NMAX = 0 with d0 = 0; NMAX = 16 with d0 = 1).
Negativity on an interval: all Bernstein coefficients < 0, else bisect (exact; depth < 16).
Usage: python3 lp_verify.py out/thmB3_certs.json        (B''':  s(tb), start ta^2 < 1/6, end -4323/10000)
       python3 lp_verify.py out/C60_certs.json 1/2    (C60:   s = 1/2, start -43/100, end -6667/10000)
       python3 lp_verify.py out/thmB4_certs.json n16  (B'''': s(tb), d0 = 1, NMAX = 16, start -4323/10000, end -445/1000)
       python3 lp_verify.py out/C50_certs.json c50    (s = 0.6428, d0 = 1, NMAX = 16, start -445/1000, end -1/2)
       python3 lp_verify.py out/C42_certs.json c42    (s = 0.7431, d0 = 1, NMAX = 32, start -1/2, end -6667/10000)
       python3 lp_verify.py out/thmB5_certs.json b5   (B5: s = (1-tau1^2)/(1+tau1^2) after the exact close-point check
                                                        (Lemma 7') on tau-cells of width H, d0 = 1, NMAX = 16,
                                                        start -445/1000, end -4579/10000)
Exit status 0 iff ALL OK."""
import sys, json
from fractions import Fraction as Fr
from math import comb
recs = json.load(open(sys.argv[1])); MODE = sys.argv[2] if len(sys.argv) > 2 else 'b3'
MODES = {'b3': (None, 0, None, Fr(-4323, 10000)), 'n16': (None, 16, Fr(-4323, 10000), Fr(-445, 1000)),
         'c50': (Fr('0.6428'), 16, Fr(-445, 1000), Fr(-1, 2)), 'c42': (Fr('0.7431'), 32, Fr(-1, 2), Fr(-6667, 10000)),
         'b5': (None, 16, Fr(-445, 1000), Fr(-4579, 10000))}
SFIX, NMAX, START, END = MODES[MODE] if MODE in MODES else (Fr(MODE), 0, Fr(-43, 100), Fr(-6667, 10000))
def csq(t, tau): return t * t * tau * tau / (1 - t * t)
def closept_ok(tb, ta, tau1, H):
    """Lemma 7' check: for all t in [tb, ta] and tau in (0, tau1]: (i) or (ii) (see notes, Theorem B5)."""
    k = 0
    while k * H < tau1:
        lo, hi = k * H, min((k + 1) * H, tau1)
        if not (csq(tb, hi) < (1 + 2 * tb) / (3 + 2 * tb)):
            x = csq(tb, hi); v = (1 - x) / x - 1 / (1 + 2 * tb); G = 1 / (1 + 2 * ta)
            cp = (1 - lo * lo) / (1 + lo * lo); Rr = (cp - ta * ta) / (1 - ta * ta)
            if not (v > 1 and (G - 1) / (G + 1) * (v - 1) / (v + 1) > Rr): return False
        k += 1
    return True
def s_of(t, rec=None):
    if MODE == 'b5':
        tau1 = Fr(rec['tau1']); return (1 - tau1 * tau1) / (1 + tau1 * tau1)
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
    tb, ta = Fr(r['tb']), Fr(r['ta']); d = [Fr(x) for x in r['d']]; d0 = Fr(r.get('d0', '0')); K = len(d); U = cheb_U(K)
    if i == 0: ok &= (ta < 0 and (ta * ta < Fr(1, 6) if START is None else ta == START))
    else: ok &= (ta == prev)
    prev = tb; ok &= (tb < ta < 0) and all(x >= 0 for x in d) and (d0 == (1 if NMAX else 0))
    if MODE in ('b3', 'n16', 'b5'): ok &= tb > Fr(-1, 2)
    if MODE == 'b5':
        cp = closept_ok(tb, ta, Fr(r['tau1']), Fr(r['H'])); ok &= cp
        print('  close-point check (Lemma 7\') on (0, tau1]:', cp)
    c = [Fr(0)] * (K + 1); c[0] = d0
    for k in range(1, K + 1):
        for j, u in enumerate(U[k]): c[j] += d[k - 1] * u / (k + 1)
    s = s_of(tb, r); ok &= (Fr(-1) < tb < s < 1); c1 = neg_on(c, tb, s)
    h = [6 * a for a in c]; h[0] += ev(c, Fr(1)) - NMAX; c2 = neg_on(h, tb, ta)
    ok &= c1 and c2
    print(r['tb'], r['ta'], 'deg', K, 'd0', d0, 's(tb)=%.6f' % float(s), 'C1', c1, 'C2', c2, flush=True)
ok &= (prev == END)
print('ALL OK' if ok else 'FAILED', 'final tb =', prev, '=', float(prev))
sys.exit(0 if ok else 1)
