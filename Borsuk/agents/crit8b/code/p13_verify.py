#!/usr/bin/env python3
"""Independent exact verifier for the P13 certificate (out/p13_cert.json).
Claim: if (Y_v)_{v in Z13} are subspaces of R^D (or any field with a symmetric form, as long as dimensions of sums form a
polymatroid and orthogonal subspaces with one side anisotropic are independent) with Y_v ⊥ Y_w whenever w - v in {±1, ±5},
then sum_v dim Y_v <= LAMBDA * dim(sum_v Y_v) <= LAMBDA * D.
Checks, all in exact rational arithmetic and recomputed from scratch (own orbit computation under x -> a x + b, a in {1,5,8,12}):
 (1) every mu-row is the orbit image of a genuine elemental Shannon instance (submodular (S,i,j), i,j not in S, or monotone
     r(V) - r(V - i)), with the stored coefficient vector, and mu >= 0;
 (2) every nu-row is the orbit image of a genuine additivity instance: star (v, T) with T ⊆ N(v), or square v with
     {v, v+6} x {v+1, v+5} ⊆ E;
 (3) sum mu*s + sum nu*e + sum pi*x == LAMBDA * x[V] - 13 * x[single]  exactly, with pi >= 0;
 (4) LAMBDA = 169/42, hence for D <= 41: sum dims <= floor(169 D / 42) = 4D.
Usage: p13_verify.py CERT.json"""
import sys, json, itertools
from fractions import Fraction
c = json.load(open(sys.argv[1]))
n = 13; NV = 1 << n; FULL = NV - 1; E = {1, 5, 8, 12}
grp = [[(a * x + b) % n for x in range(n)] for a in (1, 5, 8, 12) for b in range(n)]
# group sanity: each map is an automorphism
for p in grp:
    for x in range(n):
        for s in E: assert (p[(x + s) % n] - p[x]) % n in E
def img(m, p):
    o = 0
    for x in range(n):
        if m >> x & 1: o |= 1 << p[x]
    return o
canon = [min(img(m, p) for p in grp) for m in range(NV)]
reps = sorted(set(canon)); assert reps == c['orbit_reps'], 'orbit list mismatch'
oid = {r_: k for k, r_ in enumerate(reps)}
def orow(coefs):
    d = {}
    for m, v in coefs:
        if m == 0: continue
        k = oid[canon[m]]; d[k] = d.get(k, 0) + v
    return sorted([k, v] for k, v in d.items() if v != 0)
nv_ = len(reps); acc = [Fraction(0)] * nv_
for inst, rowc, mu in c['mu']:
    mu = Fraction(mu); assert mu >= 0
    if inst[0] == 'sub':
        _, Sm, i, j = inst; assert not Sm >> i & 1 and not Sm >> j & 1 and i != j
        r_ = orow([(Sm | 1 << i, 1), (Sm | 1 << j, 1), (Sm | 1 << i | 1 << j, -1), (Sm, -1)])
    else:
        _, i = inst; r_ = orow([(FULL, 1), (FULL ^ 1 << i, -1)])
    assert r_ == rowc, 'mu row mismatch %s' % (inst,)
    for k, v in r_: acc[k] += mu * v
for inst, rowc, nu in c['nu']:
    nu = Fraction(nu)
    if inst[0] == 'star':
        _, v, T = inst; assert all((t - v) % n in E for t in T) and len(set(T)) == len(T) and v not in T
        Tm = sum(1 << t for t in T); r_ = orow([(Tm | 1 << v, 1), (Tm, -1), (1 << v, -1)])
    else:
        _, v = inst; a, b, cc, d = v, (v + 1) % n, (v + 6) % n, (v + 5) % n
        for x, y in ((a, b), (b, cc), (cc, d), (d, a)): assert (y - x) % n in E
        AC = 1 << a | 1 << cc; BD = 1 << b | 1 << d; r_ = orow([(AC | BD, 1), (AC, -1), (BD, -1)])
    assert r_ == rowc, 'nu row mismatch %s' % (inst,)
    for k, vv in r_: acc[k] += nu * vv
for k, pi in c['pi']:
    pi = Fraction(pi); assert pi >= 0; acc[k] += pi
lam = Fraction(c['LAMBDA']); assert lam == Fraction(169, 42)
target = [Fraction(0)] * nv_; target[oid[canon[FULL]]] += lam; target[oid[canon[1]]] += -13
assert oid[canon[1]] == c['single_orbit'] and oid[canon[FULL]] == c['full_orbit']
assert acc == target, 'identity fails'
bounds = {D: (169 * D) // 42 for D in (3, 8, 9, 10, 12, 41, 42)}
print(json.dumps({'VERDICT': 'P13 CERTIFIED', 'LAMBDA': str(lam), 'mu_rows': len(c['mu']), 'nu_rows': len(c['nu']), 'pi': len(c['pi']),
                  'floor_bounds': bounds, 'max_subset_size_used': max(bin(reps[k]).count('1') for k in range(nv_) if any(k == kk for _, rr, _m in c['mu'] for kk, _v in rr))}))
