#!/usr/bin/env python3
"""Independent verifier for Z_q-symmetric level-2 certificates (circ_sos_cert.py output) that H = Cay(Z_q, ±S) is not a
diameter subgraph in R^d.  Independent of the orbit bookkeeping: expands the full polynomial
   LHS(G) = sum_i [ZS-, ZA-, non-edge terms]_i + kappa + (1,G)^T W (1,G) - sum_i l_e,i(G)(D_e,i - 1) - sum_i mu_i(G) sum_b G_ib
in the Gram entries g{a,b} (unordered vertex pairs, a <= b) and checks that every coefficient is exactly 0.
For a centred realisation (sum x_i = 0) in R^d: D_e = 1, sum_b G_ib = 0, and every term of Phi is >= 0
(S-terms: Gram of traceless symmetric tensors in R^d; A-terms: Gram of bivectors; (1 - D_f) >= 0 times lam_f >= 0 or <Zf,G>);
so 0 <= Phi = -kappa - (1,G)^T W (1,G) < 0 if W >= 0 and kappa > 0 — contradiction.
PSD: Zf exactly (Fraction LDL^T); ZS, ZA, W via their Fourier blocks (translation-invariant matrices), t = 0 exactly,
t >= 1 in mpmath interval arithmetic (iv, 200 bits) — a different library than circ_sos_cert.py (python-flint).
Usage: circ_sos_verify.py CERT.json[.gz]"""
import sys, json, time, gzip
from fractions import Fraction as F
from mpmath import iv
iv.prec = 200
t0 = time.time()
c = json.load(gzip.open(sys.argv[1], 'rt') if sys.argv[1].endswith('.gz') else open(sys.argv[1]))
q, S, d = c['q'], c['S'], c['d']; k2 = q // 2; kt = (q - 1) // 2; EVEN = (q % 2 == 0)
SS = {s % q for s in S} | {(-s) % q for s in S}
adj = lambda a, b: a != b and ((b - a) % q) in SS
kap = F(c['kappa']); w00 = F(c['w00']); w0 = [F(v) for v in c['w0']]
parse3 = lambda dct: {tuple(int(z) for z in k.split(',')): F(v) for k, v in dct.items()}
zs, za, w = parse3(c['zs']), parse3(c['za']), parse3(c['w'])
zf = {int(f): [[F(v) for v in row] for row in M] for f, M in c['zf'].items()}
lam = {int(f): F(v) for f, v in c['lam'].items()}
ell = {int(e): [F(v) for v in L] for e, L in c['l'].items()}
mu = [F(v) for v in c['mu']]
key = lambda a, b: (min(a % q, b % q), max(a % q, b % q))                  # unordered vertex pair
def pr(i, dl): return key(i, i + dl)                                          # the certificate's pair (i, delta)
# sanity of the orbit families against the graph
assert all(not adj(0, f) for f in zf) and all(adj(0, e) for e in ell)
assert sorted(list(zf) + list(ell)) == list(range(1, k2 + 1)), 'every difference class must be an edge or a non-edge orbit'
# structural prerequisites of the PSD tests (reviewer a2a72b18): index ranges and exact symmetries
for nm, z_, lo in (('zs', zs, 0), ('za', za, 1), ('w', w, 0)):
    for (a, b, t), v in z_.items():
        assert lo <= a <= k2 and lo <= b <= k2 and 0 <= t < q, (nm, 'index out of range', a, b, t)
        assert z_.get((b, a, (-t) % q), F(0)) == v, (nm, 'not symmetric', a, b, t)
for f, M in zf.items():
    assert len(M) == q and all(len(row) == q for row in M), ('Zf shape', f)
    assert all(M[a][b] == M[b][a] for a in range(q) for b in range(q)), ('Zf not symmetric', f)
assert set(lam) == set(zf) and len(w0) == k2 + 1 and len(mu) == 1 + q * (k2 + 1) and all(len(L) == 1 + q * (k2 + 1) for L in ell.values())
print(json.dumps({'structure': 'ok'}), flush=True)
P = {}
def add(m, v):
    if v == 0: return
    m = tuple(sorted(m)); P[m] = P.get(m, F(0)) + v
def addprod(A, B, coef):
    # A, B: lists of (coef, key) linear forms (B may include constant with key None)
    for ca, ka in A:
        for cb, kb in B:
            ms = tuple(k_ for k_ in (ka, kb) if k_ is not None)
            add(ms, coef * ca * cb)
half = F(1, 2); invd = F(1, d)
for (d1, d2, tau), v in zs.items():
    for i in range(q):
        a, b, cc, e = i, i + d1, i + tau, i + tau + d2
        add((key(a, cc), key(b, e)), v * half); add((key(a, e), key(b, cc)), v * half); add((key(a, b), key(cc, e)), -v * invd)
for (d1, d2, tau), v in za.items():
    for i in range(q):
        a, b, cc, e = i, i + d1, i + tau, i + tau + d2
        add((key(a, cc), key(b, e)), v * half); add((key(a, e), key(b, cc)), -v * half)
print(json.dumps({'stage': 'S,A', 'monomials': len(P), 'sec': round(time.time() - t0, 1)}), flush=True)
def Dform(a, b): return [(F(1), key(a, a)), (F(1), key(b, b)), (F(-2), key(a, b))]
for f, M in zf.items():
    for i in range(q):
        oneminusD = [(F(1), None)] + [(-cf, k_) for cf, k_ in Dform(i, i + f)]
        lin = [(lam[f], None)] + [(M[a][b], key(a + i, b + i)) for a in range(q) for b in range(q) if M[a][b] != 0]
        addprod(oneminusD, lin, F(1))
print(json.dumps({'stage': 'nonedges', 'monomials': len(P), 'sec': round(time.time() - t0, 1)}), flush=True)
add((), kap); add((), w00)
for i in range(q):
    for dl in range(k2 + 1): add((pr(i, dl),), 2 * w0[dl])
for (d1, d2, tau), v in w.items():
    for i in range(q): add((pr(i, d1), pr(i + tau, d2)), v)
for e, L in ell.items():
    for i in range(q):
        lf = [(L[0], None)] + [(L[1 + j * (k2 + 1) + dl], pr(j + i, dl)) for j in range(q) for dl in range(k2 + 1) if L[1 + j * (k2 + 1) + dl] != 0]
        Dm1 = [(F(-1), None)] + Dform(i, i + e)
        addprod(lf, Dm1, F(-1))
for i in range(q):
    lf = [(mu[0], None)] + [(mu[1 + j * (k2 + 1) + dl], pr(j + i, dl)) for j in range(q) for dl in range(k2 + 1) if mu[1 + j * (k2 + 1) + dl] != 0]
    cen = [(F(1), key(i, b)) for b in range(q)]
    addprod(lf, cen, F(-1))
bad = [(m, v) for m, v in P.items() if v != 0]
print(json.dumps({'stage': 'identity', 'monomials': len(P), 'nonzero': len(bad), 'example': str(bad[:2])[:200], 'sec': round(time.time() - t0, 1)}), flush=True)
def ldl_exact(M):
    A = [row[:] for row in M]; n = len(A)
    for cidx in range(n):
        piv = A[cidx][cidx]
        if piv <= 0: return False
        for i in range(cidx + 1, n):
            if A[i][cidx] == 0: continue
            f_ = A[i][cidx] / piv
            for j in range(cidx + 1, n):
                if A[cidx][j]: A[i][j] -= f_ * A[cidx][j]
    return True
def ldl_iv(M):
    A = [row[:] for row in M]; n = len(A)
    for cidx in range(n):
        piv = A[cidx][cidx]
        if not (piv.a > 0): return False
        for i in range(cidx + 1, n):
            f_ = A[i][cidx] / piv
            for j in range(cidx + 1, n): A[i][j] = A[i][j] - f_ * A[cidx][j]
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
r_zf = all(ldl_exact(M) for M in zf.values())
r_zs = fourier_psd(zs, list(range(k2 + 1))); r_za = fourier_psd(za, list(range(1, k2 + 1)))
r_w = fourier_psd(w, list(range(k2 + 1)), extra=(w00, w0))
ok = (not bad) and r_zf and r_zs == 'ok' and r_za == 'ok' and r_w == 'ok' and all(v >= 0 for v in lam.values()) and kap > 0
print(json.dumps({'identity_exact': not bad, 'Zf_psd': r_zf, 'ZS': r_zs, 'ZA': r_za, 'W': r_w, 'lam>=0': all(v >= 0 for v in lam.values()),
                  'kappa': str(kap), 'VERDICT': 'CERTIFIED: no realisation' if ok else 'NOT CERTIFIED', 'sec': round(time.time() - t0, 1)}), flush=True)
