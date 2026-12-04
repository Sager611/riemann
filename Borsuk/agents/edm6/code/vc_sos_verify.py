#!/usr/bin/env python3
"""Independent verifier for Z_q-symmetric level-2 certificates (vc_sos_cert.py output) that Cay(Z_q, +-S) has NO rank-d vector
colouring with edge threshold TH: no unit vectors a_0..a_{q-1} in R^d with <a_u, a_v> <= -TH on every edge.
Expands the full polynomial in the Gram entries g{a,b} (unordered vertex pairs, so the even-q identification is automatic)
  LHS = sum_i [S-, A-terms]_i + sum_{e,i} g_{e,i} (lam_e + <Ze, G>_i) + sum lam2 g g + kappa + (1,G)^T W (1,G) - sum_i l_i(G)(g{i,i} - 1)
where g_{e,i} = -TH - g{i,i+e}, and checks every coefficient is exactly 0.  For a feasible configuration: S-terms >= 0
(Gram of traceless symmetric tensors, rank <= d), A-terms >= 0 (bivectors), g >= 0, lam >= 0, <Ze, G> >= 0 (Ze, G PSD),
unit terms vanish; hence 0 <= sum(...) = -kappa - (1,G)^T W (1,G) < 0 if W PSD, kappa > 0 — contradiction.
PSD: Ze exactly (Fraction LDL^T); ZS, ZA, W by Fourier blocks: t = 0 (and q/2) exactly, t >= 1 in mpmath interval arithmetic.
Usage: vc_sos_verify.py CERT.json[.gz]"""
import sys, json, time, gzip
from fractions import Fraction as F
from mpmath import iv
iv.prec = 200
t0 = time.time()
c = json.load(gzip.open(sys.argv[1], 'rt') if sys.argv[1].endswith('.gz') else open(sys.argv[1]))
q, S, d = c['q'], c['S'], c['d']; TH = F(c['TH']); k2 = q // 2; kt = (q - 1) // 2; EVEN = (q % 2 == 0)
if not (isinstance(q, int) and isinstance(d, int) and q >= 3 and d >= 1): raise SystemExit('bad q/d')
SS = {s % q for s in S} | {(-s) % q for s in S}
adj = lambda a, b: a != b and ((b - a) % q) in SS
kap = F(c['kappa']); w00 = F(c['w00']); w0 = [F(v) for v in c['w0']]
parse3 = lambda dct: {tuple(int(z) for z in k.split(',')): F(v) for k, v in dct.items()}
zs, za, w = parse3(c['zs']), parse3(c['za']), parse3(c['w'])
ze = {int(e): [[F(v) for v in row] for row in M] for e, M in c['ze'].items()}
lam = {int(e): F(v) for e, v in c['lam'].items()}
lam2 = parse3(c.get('lam2', {}))
unit = [F(v) for v in c['unit']]
key = lambda a, b: (min(a % q, b % q), max(a % q, b % q))
def pr(i, dl): return key(i, i + dl)
# structure checks (explicit, not assert-based, so they survive python -O)
def need(cond, msg):
    if not cond: raise SystemExit('STRUCTURE FAIL: ' + msg)
need(all(adj(0, e) for e in ze) and sorted(ze) == sorted(dl for dl in range(1, k2 + 1) if dl in SS), 'edge orbits')
need(set(lam) == set(ze), 'lam keys')
for nm, z_, lo in (('zs', zs, 0), ('za', za, 1), ('w', w, 0)):
    for (a, b, t), v in z_.items():
        need(lo <= a <= k2 and lo <= b <= k2 and 0 <= t < q, nm + ' index')
        need(z_.get((b, a, (-t) % q), F(0)) == v, nm + ' symmetry')
for e, M in ze.items():
    need(len(M) == q and all(len(row) == q for row in M), 'Ze shape')
    need(all(M[a][b] == M[b][a] for a in range(q) for b in range(q)), 'Ze symmetry')
for (e1, e2, t), v in lam2.items():
    need(e1 in ze and e2 in ze and 0 <= t < q, 'lam2 index')
need(len(w0) == k2 + 1 and len(unit) == 1 + q * (k2 + 1), 'lengths')
print(json.dumps({'structure': 'ok'}), flush=True)
P = {}
def add(m, v):
    if v == 0: return
    m = tuple(sorted(m)); P[m] = P.get(m, F(0)) + v
def addprod(A, B, coef):
    for ca, ka in A:
        for cb, kb in B:
            add(tuple(k_ for k_ in (ka, kb) if k_ is not None), coef * ca * cb)
half = F(1, 2); invd = F(1, d)
for (d1, d2, tau), v in zs.items():
    for i in range(q):
        a, b, cc, e = i, i + d1, i + tau, i + tau + d2
        add((key(a, cc), key(b, e)), v * half); add((key(a, e), key(b, cc)), v * half); add((key(a, b), key(cc, e)), -v * invd)
for (d1, d2, tau), v in za.items():
    for i in range(q):
        a, b, cc, e = i, i + d1, i + tau, i + tau + d2
        add((key(a, cc), key(b, e)), v * half); add((key(a, e), key(b, cc)), -v * half)
gform = lambda i, e: [(-TH, None), (F(-1), key(i, i + e))]
for e, M in ze.items():
    for i in range(q):
        lin = [(lam[e], None)] + [(M[a][b], key(a + i, b + i)) for a in range(q) for b in range(q) if M[a][b] != 0]
        addprod(gform(i, e), lin, F(1))
for (e1, e2, t), v in lam2.items():
    for i in range(q): addprod(gform(i, e1), gform(i + t, e2), v)
add((), kap); add((), w00)
for i in range(q):
    for dl in range(k2 + 1): add((pr(i, dl),), 2 * w0[dl])
for (d1, d2, tau), v in w.items():
    for i in range(q): add((pr(i, d1), pr(i + tau, d2)), v)
for i in range(q):
    lf = [(unit[0], None)] + [(unit[1 + j * (k2 + 1) + dl], pr(j + i, dl)) for j in range(q) for dl in range(k2 + 1) if unit[1 + j * (k2 + 1) + dl] != 0]
    addprod(lf, [(F(1), key(i, i)), (F(-1), None)], F(-1))
bad = [(m, v) for m, v in P.items() if v != 0]
print(json.dumps({'stage': 'identity', 'monomials': len(P), 'nonzero': len(bad), 'example': str(bad[:2])[:200], 'sec': round(time.time() - t0, 1)}), flush=True)
def ldl_exact(M):
    A = [row[:] for row in M]; n = len(A)
    for ci in range(n):
        piv = A[ci][ci]
        if piv <= 0: return False
        for i in range(ci + 1, n):
            if A[i][ci] == 0: continue
            f_ = A[i][ci] / piv
            for j in range(ci + 1, n):
                if A[ci][j]: A[i][j] -= f_ * A[ci][j]
    return True
def ldl_iv(M):
    A = [row[:] for row in M]; n = len(A)
    for ci in range(n):
        piv = A[ci][ci]
        if not (piv.a > 0): return False
        for i in range(ci + 1, n):
            f_ = A[i][ci] / piv
            for j in range(ci + 1, n): A[i][j] = A[i][j] - f_ * A[ci][j]
    return True
def fourier_psd(z, dset, extra=None):
    n = len(dset)
    M0 = [[sum((z.get((a, b, t), F(0)) for t in range(q)), F(0)) for b in dset] for a in dset]
    if extra is not None:
        c00, c0 = extra
        M0 = [[c00] + [c0[b] for b in dset]] + [[c0[a]] + [M0[i][j] / q for j in range(n)] for i, a in enumerate(dset)]
    if not ldl_exact(M0): return 't=0 fails'
    if EVEN:
        Mh = [[sum((z.get((a, b, t), F(0)) * (1 if t % 2 == 0 else -1) for t in range(q)), F(0)) for b in dset] for a in dset]
        if not ldl_exact(Mh): return 't=q/2 fails'
    for tt in range(1, kt + 1):
        Re = [[iv.mpf(0)] * n for _ in range(n)]; Im = [[iv.mpf(0)] * n for _ in range(n)]
        for i, a in enumerate(dset):
            for j, b in enumerate(dset):
                sr = iv.mpf(0); si = iv.mpf(0)
                for t in range(q):
                    v = z.get((a, b, t))
                    if not v: continue
                    ang = 2 * iv.pi * ((tt * t) % q) / q
                    vv = iv.mpf(v.numerator) / v.denominator
                    sr += vv * iv.cos(ang); si += vv * iv.sin(ang)
                Re[i][j] = sr; Im[i][j] = si
        Big = [[Re[i][j] for j in range(n)] + [-Im[i][j] for j in range(n)] for i in range(n)] + [[Im[i][j] for j in range(n)] + [Re[i][j] for j in range(n)] for i in range(n)]
        if not ldl_iv(Big): return 't=%d fails' % tt
    return 'ok'
r_ze = all(ldl_exact(M) for M in ze.values())
r_zs = fourier_psd(zs, list(range(k2 + 1))); r_za = fourier_psd(za, list(range(1, k2 + 1)))
r_w = fourier_psd(w, list(range(k2 + 1)), extra=(w00, w0))
lam_ok = all(v >= 0 for v in lam.values()) and all(v >= 0 for v in lam2.values())
ok = (not bad) and r_ze and r_zs == 'ok' and r_za == 'ok' and r_w == 'ok' and lam_ok and kap > 0 and TH > 0
print(json.dumps({'identity_exact': not bad, 'Ze_psd': r_ze, 'ZS': r_zs, 'ZA': r_za, 'W': r_w, 'lam>=0': lam_ok, 'TH': str(TH),
                  'kappa': str(kap), 'VERDICT': 'CERTIFIED: no rank-%d vector colouring with threshold %s' % (d, TH) if ok else 'NOT CERTIFIED', 'sec': round(time.time() - t0, 1)}), flush=True)
