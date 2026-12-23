"""Exact check of DATUM.md. Bearings are carried as (cos, sin) in rational intervals; unit pairs are checked symbolically by squares.
The rule (returns with budget (1), guarded switches with any switch marks) is evaluated by brute force at sample phases, with a mutated datum as control."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt, degrees, acos
import sys
def need(c, m):
    if not c: print('FAILED', m); sys.exit(1)
N = 10**40
class I:                                       # rational interval
    def __init__(s, a, b=None): s.a, s.b = Q(a), Q(a if b is None else b)
    def __add__(s, o): o = o if isinstance(o, I) else I(o); return I(s.a+o.a, s.b+o.b)
    def __neg__(s): return I(-s.b, -s.a)
    def __sub__(s, o): return s + (-(o if isinstance(o, I) else I(o)))
    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o); p = [s.a*o.a, s.a*o.b, s.b*o.a, s.b*o.b]; return I(min(p), max(p))
def root(q): v = isqrt(q.numerator*N*N//q.denominator); return I(Q(v, N), Q(v+1, N))
c120, s120 = I(Q(-1, 2)), root(Q(3, 4))
add = lambda p, q: (p[0]*q[0] - p[1]*q[1], p[1]*q[0] + p[0]*q[1]); inv = lambda p: (p[0], -p[1])
phi = (I(Q(-1, 3)), root(Q(8, 9))); psi = (I(Q(-5, 6)), root(Q(11, 36))); r120 = (c120, s120); zero = (I(1), I(0))
sites = {'y': ('Y', zero, 2), "y'": (0, psi, 2), 'x': (2, inv(phi), 1), "x'": (0, add(r120, inv(phi)), 1), 'z': (2, phi, 1), "z'": (0, add(phi, inv(r120)), 1)}
def dotW(a, b):
    if a == 'Y' and b == 'Y': return Q(1, 4)
    if 'Y' in (a, b): t = b if a == 'Y' else a; return Q(-1, 4) if t == 2 else Q(1, 8)
    return Q(1, 4) if a == b else Q(-1, 8)
def dot(m, n):
    (a, p, _), (b, q, _) = sites[m], sites[n]; d = add(p, inv(q)); return I(dotW(a, b)) + d[0]*Q(3, 4)
E = {frozenset(e) for e in (('y', 'x'), ('y', 'z'), ('y', "y'"), ('x', "x'"), ('z', "z'"))}; names = list(sites); low = 9
for i, m in enumerate(names):
    for n in names[i+1:]:
        v = dot(m, n)
        if frozenset((m, n)) in E: need(v.a <= Q(-1, 2) <= v.b and v.b - v.a < Q(1, 10**30), (m, n))
        else: need(v.a > Q(-9, 20), (m, n)); low = min(low, v.a)
# exact unit values: cos phi = -1/3 : -1/4 + 3/4*(-1/3) = -1/2 ; cos psi = -5/6 : 1/8 + 3/4*(-5/6) = -1/2 ; 120 deg : -1/8 - 3/8 = -1/2
need(Q(-1, 4) + Q(3, 4)*Q(-1, 3) == Q(-1, 2) and Q(1, 8) + Q(3, 4)*Q(-5, 6) == Q(-1, 2) and Q(-1, 8) - Q(3, 8) == Q(-1, 2), 'unit values')
print('six sites compatible; unit pairs exactly', sorted(''.join(sorted(e)) for e in E), '; least other product %.4f' % float(low))
P, S = degrees(acos(-1/3)), degrees(acos(-5/6)); TH = {'y': 0, "y'": S, 'x': -P, "x'": 120-P, 'z': P, "z'": P-120}; LAM = {'y': S-120, "y'": S-120, 'x': 0, "x'": 0, 'z': 0, "z'": 0}; MK = {k: v[2] for k, v in sites.items()}
def passes(s, drop=()):
    V = [v for v in names if v not in drop]; r = {v: (TH[v]-s) % 360 for v in V}; un = lambda a, b: frozenset((a, b)) in E
    lam = {v: LAM[v] if any(un(v, w) and MK[v] == MK[w] for w in V) else None for v in V}         # None = inactive, takes its own colour
    A = [v for v in V if lam[v] is not None]; plus, minus = [v for v in A if 120 <= r[v] <= 240], [v for v in A if r[v] >= 240]
    if any(un(a, b) and MK[a] == MK[b] and r[a] <= 120 and r[b] <= 120 for a in A for b in A): return False
    cost = {**{v: r[v]-120 for v in plus}, **{v: 360-r[v] for v in minus}}; res = plus + minus
    for bits in product((0, 1), repeat=len(res)):
        R = {v for v, b in zip(res, bits) if b}
        if any(cost[v] >= lam[v] for v in R) or any(MK[v] == MK[w] and cost[v]+cost[w] >= max(lam[v], lam[w]) for v in R if v in plus for w in R if w in minus): continue
        def ok(X, Y):
            return any(all(a in R or b in R or any(MK[c] == j and all(not un(c, w) or w in R for w in Y) for c in (a, b)) for a in X for b in X if a < b and un(a, b)) for j in (0, 1, 2))
        if ok(plus, minus) and ok(minus, plus): return True
    return False
inside = [P + (240-2*P)*k/40 for k in range(1, 40)]
need(not any(passes(s) for s in inside), 'interval'); need(all(passes(s) for s in (-65, -60, -55)), 'escape')
need(any(passes(s, ("x'", "z'")) for s in inside), 'control: without the partners of x and z the same phases must pass')
print('39 phases in (%.2f, %.2f) all fail for every switch mark; phases near -60 pass; control without partners passes' % (P, 240-P))
# Lemma 7 arithmetic
K = lambda R: (3-2*R)/(R*(4*R-3)); R = Q(1971, 2000); need(K(R)*(Q(135, 64)-R)**2 < Q(45, 32) and not K(Q(196, 200))*(Q(135, 64)-Q(196, 200))**2 < Q(45, 32), 'band')
print('Lemma 7: inequality holds at R = 1971/2000, fails at R = 49/50')
