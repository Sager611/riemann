#!/usr/bin/env python3
"""Exact non-obtuse sets with dense orthogonality via self-dual completion (node Q6 / c(n)).  S = primitive integer vectors with
pairwise <s, t> >= 0.  Step: pick n-1 vectors of S, z = integer generator of their orthogonal complement (cofactors), keep +-z if
<z, s> >= 0 for all s (then z is an extreme ray of the dual cone cone(S)* and S + z stays non-obtuse, z orthogonal to >= n-1
vectors).  Among sampled candidates add those with most orthogonal partners.  Every 10 additions: SAT test of K-colourability of
the orthogonality graph (pairs with <s, t> = 0 exactly).  UNSAT -> chi > K: certificate written to OUT (exact integer vectors).
K = n tests c(n) > n; K = n + 1 tests for a Borsuk counterexample in R^n.  Usage: sdc_gen.py n SEED MAXSIZE K OUT [START]"""
import sys, random, json, math, itertools
from functools import reduce
from pysat.solvers import Cadical153
n, seed, MAXS, K, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
start = sys.argv[6] if len(sys.argv) > 6 else 'diag'
rnd = random.Random(seed)
def det(M):
    M = [r[:] for r in M]; m = len(M); sign = 1; prev = 1
    for k in range(m - 1):
        if M[k][k] == 0:
            sw = next((i for i in range(k + 1, m) if M[i][k] != 0), None)
            if sw is None: return 0
            M[k], M[sw] = M[sw], M[k]; sign = -sign
        for i in range(k + 1, m):
            for j in range(k + 1, m): M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[m - 1][m - 1]
def perp(rows):
    z = [(-1) ** i * det([r[:i] + r[i + 1:] for r in rows]) for i in range(n)]
    g = reduce(math.gcd, [abs(x) for x in z]);
    return None if g == 0 else tuple(x // g for x in z)
dot = lambda a, b: sum(x * y for x, y in zip(a, b))
if start in ('diag', 'rand'):
    S = []; tries = 0; want = n + 2 if start == 'diag' else 2 * n + 4
    while len(S) < want and tries < 100000:
        tries += 1
        v = tuple(3 + rnd.randint(-2, 2) for _ in range(n)) if start == 'diag' else tuple(rnd.randint(-3, 3) for _ in range(n))
        if any(v) and all(dot(v, s) >= 0 for s in S) and v not in S: S.append(v)
else:
    S = [tuple(v) for v in json.load(open(start))]
def colourable(S):
    m = len(S); E = [(i, j) for i in range(m) for j in range(i + 1, m) if dot(S[i], S[j]) == 0]
    sol = Cadical153(); var = lambda i, c: i * K + c + 1
    for i in range(m): sol.add_clause([var(i, c) for c in range(K)])
    for i, j in E:
        for c in range(K): sol.add_clause([-var(i, c), -var(j, c)])
    for c in range(K - 1):   # symmetry: vertex 0 colour 0 (weak)
        pass
    sol.add_clause([var(0, 0)])
    r = sol.solve(); sol.delete(); return r, len(E)
added = 0; stall = 0; log = []; selfdual = False
while len(S) < MAXS and stall < 30:
    cands = {}
    for _ in range(400):
        rows = [list(r) for r in rnd.sample(S, n - 1)]
        z = perp(rows)
        if z is None or max(abs(x) for x in z) > 10 ** 12: continue
        ip = [dot(z, s) for s in S]
        if all(x >= 0 for x in ip): pass
        elif all(x <= 0 for x in ip): z = tuple(-x for x in z); ip = [-x for x in ip]
        else: continue
        if z in S or z in cands: continue
        cands[z] = sum(1 for x in ip if x == 0)
    if not cands:
        stall += 1
        if stall >= 3 and math.comb(len(S), n - 1) <= 3 * 10 ** 5:   # exhaustive dual rays: none new -> cone(S) is self-dual
            for rows in itertools.combinations(S, n - 1):
                z = perp([list(r) for r in rows])
                if z is None: continue
                ip = [dot(z, t) for t in S]
                if all(x <= 0 for x in ip): z = tuple(-x for x in z); ip = [-x for x in ip]
                if all(x >= 0 for x in ip) and z not in S: cands[z] = sum(1 for x in ip if x == 0)
            if not cands: stall = 99; selfdual = True; break
        else: continue
    stall = 0
    best = sorted(cands.items(), key=lambda kv: -kv[1])[:3]
    for z, deg in best:
        if all(dot(z, s) >= 0 for s in S): S.append(z); added += 1
    if added % 10 < 3 or len(S) >= MAXS:
        ok, ne = colourable(S)
        log.append((len(S), ne, ok))
        if not ok:
            json.dump({'n': n, 'K': K, 'seed': seed, 'S': S}, open(out, 'w')); print('UNSAT', n, K, len(S), ne, flush=True); sys.exit()
ok, ne = colourable(S)
deg = [sum(1 for t in S if dot(s_, t) == 0) for s_ in S]
print(json.dumps({'n': n, 'K': K, 'seed': seed, 'start': start, 'size': len(S), 'edges': ne, 'colourable': ok, 'selfdual': selfdual, 'maxabs': max(abs(x) for s_ in S for x in s_), 'mindeg': min(deg), 'maxdeg': max(deg)}))
