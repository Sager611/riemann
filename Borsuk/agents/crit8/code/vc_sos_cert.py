#!/usr/bin/env python3
"""Exact rounding + rigorous check of a Z_q-symmetric level-2 certificate from vc_sos_sym.py (rank-d vector colouring of
Cay(Z_q, +-S) with edge threshold TH).  Adapted from agents/graph/code/circ_sos_cert.py.
Non-W variables are rounded to rationals (zs, za symmetrised + EPS I; Ze PSD-projected, symmetrised + EPS I; lam, lam2 clipped
at 0; unit, nu free); W is DEFINED by the coefficient identity (exact), then checked PSD: Fourier blocks t = 0 (and q/2) exactly
(rational LDL^T), t >= 1 in python-flint ball arithmetic (256 bits); Ze exactly; kappa > 0.
Usage: vc_sos_cert.py IN.npz CERT.json [DEN] [EPS] [KFRAC]"""
import sys, json, math, time, numpy as np
from fractions import Fraction as F
import flint
from flint import arb
flint.ctx.prec = 256
t0 = time.time()
IN, OUT = sys.argv[1], sys.argv[2]
DEN = int(float(sys.argv[3])) if len(sys.argv) > 3 else 10 ** 12
EPS = F(sys.argv[4]) if len(sys.argv) > 4 else F(1, 10 ** 7)
KFRAC = F(sys.argv[5]) if len(sys.argv) > 5 else F(9, 10)
Dz = np.load(IN, allow_pickle=True); xv = Dz['x']; q = int(Dz['q']); S = [int(s) for s in Dz['S']]; d = int(Dz['d'])
TH = F(str(Dz['TH'])); SA = bool(Dz['SA']); SAL = [tuple(t) for t in json.loads(str(Dz['SAL']))]
k2 = q // 2; kt = (q - 1) // 2; EVEN = (q % 2 == 0)
SS = {s % q for s in S} | {(-s) % q for s in S}
E_orb = [dl for dl in range(1, k2 + 1) if dl in SS]
def pair(a, b):
    a %= q; b %= q
    if a == b: return (a, 0)
    dl = (b - a) % q
    return (a, dl) if dl <= k2 else (b, (a - b) % q)
def quad_rep(p1, p2):
    (i1, d1), (i2, d2) = p1, p2
    return min((d1, d2, (i2 - i1) % q), (d2, d1, (i1 - i2) % q))
eq = {('c',): 0}
for dl in range(k2 + 1): eq[('l', dl)] = len(eq)
for d1 in range(k2 + 1):
    for d2 in range(k2 + 1):
        for tau in range(q):
            r = quad_rep((0, d1), (tau, d2))
            if ('q',) + r not in eq: eq[('q',) + r] = len(eq)
neq = len(eq)
def mono_eq(m):
    if len(m) == 0: return eq[('c',)]
    if len(m) == 1: return eq[('l', m[0][1])]
    return eq[('q',) + quad_rep(m[0], m[1])]
def STAB(m):
    if len(m) == 0: return q
    if len(m) == 2 and EVEN and m[0][1] == m[1][1] and (m[1][0] - m[0][0]) % q == q // 2: return 2
    return 1
cols = {}; ncol = 0
def block(name, size):
    global ncol
    cols[name] = (ncol, size); ncol += size
block('kappa', 1)
block('zs', (k2 + 1) ** 2 * q); block('za', k2 * k2 * q); block('w', (k2 + 1) ** 2 * q); block('w0', k2 + 1); block('w00', 1)
for e_ in E_orb: block(('ze', e_), q * q); block(('lam', e_), 1)
if SA: block('lam2', len(SAL))
block('unit', 1 + (k2 + 1) * q)
if EVEN: block('nu', 1 + (k2 + 1) * q)
assert ncol == len(xv), (ncol, len(xv))
zs_idx = lambda d1, d2, tau: cols['zs'][0] + (d1 * (k2 + 1) + d2) * q + tau
za_idx = lambda d1, d2, tau: cols['za'][0] + ((d1 - 1) * k2 + (d2 - 1)) * q + tau
pidx = lambda p: p[0] * (k2 + 1) + p[1]
R = lambda v: F(int(round(float(v) * DEN)), DEN)
val = {}
val[cols['kappa'][0]] = F(float(xv[cols['kappa'][0]])).limit_denominator(10 ** 6) * KFRAC
for idxf, dset in ((zs_idx, range(k2 + 1)), (za_idx, range(1, k2 + 1))):
    for d1 in dset:
        for d2 in dset:
            for tau in range(q):
                v_ = (R(xv[idxf(d1, d2, tau)]) + R(xv[idxf(d2, d1, (-tau) % q)])) / 2
                if d1 == d2 and tau == 0: v_ += EPS
                val[idxf(d1, d2, tau)] = v_
for e_ in E_orb:
    b0 = cols[('ze', e_)][0]
    Zn = np.array(xv[b0:b0 + q * q], float).reshape(q, q); Zn = (Zn + Zn.T) / 2
    ew, ev = np.linalg.eigh(Zn); Zn = (ev * np.clip(ew, 0, None)) @ ev.T
    for a in range(q):
        for b in range(q):
            v_ = (R(Zn[a, b]) + R(Zn[b, a])) / 2
            if a == b: v_ += EPS
            val[b0 + a * q + b] = v_
    lv = R(xv[cols[('lam', e_)][0]]); val[cols[('lam', e_)][0]] = lv if lv > 0 else F(0)
if SA:
    b0, n2 = cols['lam2']
    for k in range(n2):
        lv = R(xv[b0 + k]); val[b0 + k] = lv if lv > 0 else F(0)
for nm_ in (['unit', 'nu'] if EVEN else ['unit']):
    b0, sz = cols[nm_]
    for j in range(sz): val[b0 + j] = R(xv[b0 + j])
print(json.dumps({'rounded': len(val), 'sec': round(time.time() - t0, 1)}), flush=True)
contrib = [F(0)] * neq
def add_poly(col, poly, orbit=True):
    v_ = val[col]
    if v_ == 0: return
    for c, m in poly: contrib[mono_eq(m)] += v_ * c * (STAB(m) if orbit else 1)
add_poly(cols['kappa'][0], [(F(1), ())], orbit=False)
for d1 in range(k2 + 1):
    for d2 in range(k2 + 1):
        for tau in range(q):
            a, b, c_, e_ = 0, d1, tau, tau + d2
            add_poly(zs_idx(d1, d2, tau), [(F(1, 2), (pair(a, c_), pair(b, e_))), (F(1, 2), (pair(a, e_), pair(b, c_))), (F(-1, d), (pair(a, b), pair(c_, e_)))])
            if d1 >= 1 and d2 >= 1:
                add_poly(za_idx(d1, d2, tau), [(F(1, 2), (pair(a, c_), pair(b, e_))), (F(-1, 2), (pair(a, e_), pair(b, c_)))])
def gpoly(i, e): return [(-TH, ()), (F(-1), (pair(i, i + e),))]
for e_ in E_orb:
    base = cols[('ze', e_)][0]
    for a in range(q):
        for b in range(q):
            pab = pair(a, b)
            add_poly(base + a * q + b, [(-TH, (pab,)), (F(-1), (pair(0, e_), pab))])
    add_poly(cols[('lam', e_)][0], gpoly(0, e_))
for k, (e1, e2, tau) in enumerate(SAL if SA else []):
    prod = [(c1 * c2, m1 + m2) for c1, m1 in gpoly(0, e1) for c2, m2 in gpoly(tau, e2)]
    add_poly(cols['lam2'][0] + k, prod)
base = cols['unit'][0]; un = [(F(1), ((0, 0),)), (F(-1), ())]
add_poly(base, [(-c, m) for c, m in un])
for i in range(q):
    for dl in range(k2 + 1):
        p = (i, dl); add_poly(base + 1 + pidx(p), [(-c, m + (p,)) for c, m in un])
if EVEN:
    base = cols['nu'][0]; dup = [(F(1), ((0, k2),)), (F(-1), ((k2, k2),))]
    add_poly(base, [(-c_, m) for c_, m in dup])
    for i in range(q):
        for dl in range(k2 + 1):
            p = (i, dl); add_poly(base + 1 + pidx(p), [(-c_, (m[0], p)) for c_, m in dup])
print(json.dumps({'contrib_sec': round(time.time() - t0, 1)}), flush=True)
w00 = -contrib[eq[('c',)]]
w0 = [-contrib[eq[('l', dl)]] / 2 for dl in range(k2 + 1)]
w = {}
for d1 in range(k2 + 1):
    for d2 in range(k2 + 1):
        for tau in range(q):
            r = quad_rep((0, d1), (tau, d2)); o = -contrib[eq[('q',) + r]]
            w[(d1, d2, tau)] = o if (d1 == d2 and tau == 0) else o / 2
def ldl_exact(M):
    A = [row[:] for row in M]; n = len(A)
    for c in range(n):
        piv = A[c][c]
        if piv <= 0: return False, c
        for i in range(c + 1, n):
            if A[i][c] == 0: continue
            f_ = A[i][c] / piv
            for j in range(c + 1, n):
                if A[c][j]: A[i][j] -= f_ * A[c][j]
    return True, None
def ldl_arb(M):
    A = [row[:] for row in M]; n = len(A); minpiv = None
    for c in range(n):
        piv = A[c][c]
        if not (piv > 0): return False, c, piv
        minpiv = piv if minpiv is None or piv < minpiv else minpiv
        for i in range(c + 1, n):
            f_ = A[i][c] / piv
            for j in range(c + 1, n): A[i][j] = A[i][j] - f_ * A[c][j]
    return True, None, minpiv
twopi_q = 2 * arb.pi() / q
cosT = {}; sinT = {}
def cs(k):
    k %= q
    if k not in cosT:
        th = twopi_q * k; cosT[k] = th.cos(); sinT[k] = th.sin()
    return cosT[k], sinT[k]
def fourier_check(getv, dset, name, extra=None):
    n = len(dset)
    M0 = [[sum((getv(a, b, tau) for tau in range(q)), F(0)) for b in dset] for a in dset]
    if extra is not None:
        c00, c0 = extra
        M0 = [[c00] + [c0[b] for b in dset]] + [[c0[a]] + [M0[i][j] / q for j in range(n)] for i, a in enumerate(dset)]
    ok, at = ldl_exact(M0)
    if not ok: return {'block': name, 't': 0, 'ok': False, 'at': at}
    if EVEN:
        Mh = [[sum((getv(a, b, tau) * (1 if tau % 2 == 0 else -1) for tau in range(q)), F(0)) for b in dset] for a in dset]
        okh, ath = ldl_exact(Mh)
        if not okh: return {'block': name, 't': q // 2, 'ok': False, 'at': ath}
    worst = None
    for t in range(1, kt + 1):
        Re = [[arb(0)] * n for _ in range(n)]; Im = [[arb(0)] * n for _ in range(n)]
        for i, a in enumerate(dset):
            for j, b in enumerate(dset):
                sr = arb(0); si = arb(0)
                for tau in range(q):
                    v_ = getv(a, b, tau)
                    if v_ == 0: continue
                    c_, s_ = cs(t * tau)
                    av = arb(v_.numerator) / v_.denominator
                    sr += av * c_; si += av * s_
                Re[i][j] = sr; Im[i][j] = si
        Mbig = [[Re[i][j] for j in range(n)] + [-Im[i][j] for j in range(n)] for i in range(n)] + \
               [[Im[i][j] for j in range(n)] + [Re[i][j] for j in range(n)] for i in range(n)]
        ok, at, mp = ldl_arb(Mbig)
        if not ok: return {'block': name, 't': t, 'ok': False, 'at': at, 'piv': str(mp)}
        worst = mp if worst is None or mp < worst else worst
    return {'block': name, 'ok': True, 'min_pivot_t>=1': str(worst)}
res = []
res.append(fourier_check(lambda a, b, tau: val[zs_idx(a, b, tau)], list(range(k2 + 1)), 'ZS')); print(json.dumps(res[-1]), flush=True)
res.append(fourier_check(lambda a, b, tau: val[za_idx(a, b, tau)], list(range(1, k2 + 1)), 'ZA')); print(json.dumps(res[-1]), flush=True)
res.append(fourier_check(lambda a, b, tau: w[(a, b, tau)], list(range(k2 + 1)), 'W', extra=(w00, w0))); print(json.dumps(res[-1]), flush=True)
for e_ in E_orb:
    b0 = cols[('ze', e_)][0]
    ok, at = ldl_exact([[val[b0 + a * q + b] for b in range(q)] for a in range(q)])
    res.append({'block': 'Ze%d' % e_, 'ok': ok, 'at': at})
lam_ok = all(val[cols[('lam', e_)][0]] >= 0 for e_ in E_orb) and (not SA or all(val[cols['lam2'][0] + k] >= 0 for k in range(len(SAL))))
kap = val[cols['kappa'][0]]
allok = all(r_['ok'] for r_ in res) and lam_ok and kap > 0
print(json.dumps({'Ze_ok': all(r_['ok'] for r_ in res if r_['block'].startswith('Ze')), 'lam_ok': lam_ok, 'kappa': str(kap),
                  'VERDICT': 'CERTIFIED (exact identity, rigorous PSD)' if allok else 'NOT CERTIFIED', 'sec': round(time.time() - t0, 1)}), flush=True)
if allok:
    c_ = {'problem': 'rank-d vector colouring, unit vectors, edges <= -TH', 'q': q, 'S': S, 'd': d, 'TH': str(TH), 'kappa': str(kap), 'eps': str(EPS), 'DEN': DEN,
          'zs': {'%d,%d,%d' % (a, b, t): str(val[zs_idx(a, b, t)]) for a in range(k2 + 1) for b in range(k2 + 1) for t in range(q) if val[zs_idx(a, b, t)] != 0},
          'za': {'%d,%d,%d' % (a, b, t): str(val[za_idx(a, b, t)]) for a in range(1, k2 + 1) for b in range(1, k2 + 1) for t in range(q) if val[za_idx(a, b, t)] != 0},
          'ze': {str(e_): [[str(val[cols[('ze', e_)][0] + a * q + b]) for b in range(q)] for a in range(q)] for e_ in E_orb},
          'lam': {str(e_): str(val[cols[('lam', e_)][0]]) for e_ in E_orb},
          'lam2': {'%d,%d,%d' % t_: str(val[cols['lam2'][0] + k]) for k, t_ in enumerate(SAL) if val[cols['lam2'][0] + k] != 0} if SA else {},
          'unit': [str(val[cols['unit'][0] + j]) for j in range(cols['unit'][1])],
          'w00': str(w00), 'w0': [str(v_) for v_ in w0], 'w': {'%d,%d,%d' % k_: str(v_) for k_, v_ in w.items() if v_ != 0}}
    json.dump(c_, open(OUT, 'w'))
