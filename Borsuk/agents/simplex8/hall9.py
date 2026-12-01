#!/usr/bin/env python3
"""simplex8: R^9 coarse list-colouring of critical neighbourhoods.  Two-level outer points p_S (|S| = k in KS), list S.
Conflict between S, S' (S ∩ S' nonempty) if |p_S - p_S'| >= 1 - 2 rho.  Find f(S) in S with no conflicting pair sharing
f(S) = f(S').  Prints distance table (m >= 1) and SAT result.  Usage: hall9.py rho [kmin kmax]"""
import sys, math, itertools, json
from pysat.solvers import Cadical153
rho = float(sys.argv[1]); kmin = int(sys.argv[2]) if len(sys.argv) > 2 else 4; kmax = int(sys.argv[3]) if len(sys.argv) > 3 else 7
n = 9; N = 10
SR = {}
for k in range(1, N):
    a = (N - k) ** 2 / k + (N - k); b = 2 * (N - k) / k + 2; c = 1 / k - 1
    r = (-b + math.sqrt(b * b - 4 * a * c)) / (2 * a); SR[k] = ((1 + (N - k) * r) / k, r)
def dist(k, l, m):
    sk, rk = SR[k]; sl, rl = SR[l]
    D2 = m * (sk - sl) ** 2 + (k - m) * (sk + rl) ** 2 + (l - m) * (rk + sl) ** 2 + (N - k - l + m) * (rk - rl) ** 2
    return math.sqrt(D2 / 2)
tab = sorted([(k, l, m, round(dist(k, l, m), 4)) for k in range(kmin, kmax + 1) for l in range(k, kmax + 1)
              for m in range(max(1, k + l - N), min(k, l) + 1) if dist(k, l, m) >= 1 - 2 * rho], key=lambda t: -t[3])
print('conflicting (k,l,m,dist):', tab)
sets = [S for k in range(kmin, kmax + 1) for S in itertools.combinations(range(N), k)]
idx = {S: i for i, S in enumerate(sets)}
var = lambda i, c: i * N + c + 1
s = Cadical153()
for S in sets: s.add_clause([var(idx[S], c) for c in S])
bad = {(k, l, m) for k, l, m, _ in tab}
nconf = 0
for a in range(len(sets)):
    S = sets[a]
    for b in range(a + 1, len(sets)):
        T = sets[b]; I = set(S) & set(T)
        if not I: continue
        k, l = sorted((len(S), len(T)))
        if (k, l, len(I)) in bad:
            nconf += 1
            for c in I: s.add_clause([-var(a, c), -var(b, c)])
ok = s.solve()
print(json.dumps({'rho': rho, 'sets': len(sets), 'conflict_pairs': nconf, 'colourable': ok}))
