"""e4_verify.py (agent t4dep): INDEPENDENT check of an E4 refutation (e4_smt.py *_unsat.json).
(1) Exact geometry (Fractions): the five contacts lie on |x|^2 = R, have positive barycentric weights (0 = sum w_a p_a, sum w = 1, all
w > 0: the smallest ball of every witness set is B(0, sqrt R) with exactly these five contacts and no 3-/4-contact representation, as
the other points satisfy |x|^2 < R); 3/10 <= R < 3/8; every witness set (contacts + its points) has all pairwise distances <= 1; the far
pairs (|x - y|^2 >= T^2) are recomputed exactly.
(2) UNSAT re-checked with cvc5 (different solver, one-hot Boolean colours instead of integer colours): no g: pool -> R^5, shifts beta_W
and colourings with strict argmax margin 1 properly colour every witness set.
Conclusion if both pass: every rule 'colour x by argmax_k g_k(x) + beta_k(K)' (g any function of the configuration and x, beta chosen
after seeing K, any K-independent tie-breaking, or closed classes) leaves a monochromatic pair at distance >= T on one witness set.
Usage: e4_verify.py UNSAT.json"""
import sys, json, itertools
from fractions import Fraction as Fr
D = json.load(open(sys.argv[1])); C0 = json.load(open(D['conf'])) if not D['conf'].startswith('free:') else None
U = [[Fr(v) for v in p] for p in D['pool']]; fam = D['family']; Tn, Td = D['T']; T2 = Fr(Tn * Tn, Td * Td); R2 = Fr(C0['R'])
def d2(a, b): return sum((x - y) ** 2 for x, y in zip(a, b))
def fail(m): print('E4 VERIFY FAIL:', m); sys.exit(2)
P = U[:5]
if [[str(v) for v in p] for p in P] != [[str(Fr(v)) for v in p] for p in C0['contacts']]: fail('pool does not start with the exact contacts')
if not all(sum(v * v for v in p) == R2 for p in P): fail('contact not on the sphere')
if not (Fr(3, 10) <= R2 < Fr(3, 8)): fail('R outside [3/10, 3/8)')
# barycentric weights: solve [p_a ; 1] w = [0 ; 1] exactly (5x5)
A = [[P[a][i] for a in range(5)] for i in range(4)] + [[Fr(1)] * 5]; rhs = [Fr(0)] * 4 + [Fr(1)]
M = [row[:] + [r] for row, r in zip(A, rhs)]
for c in range(5):
    piv = next(i for i in range(c, 5) if M[i][c] != 0); M[c], M[piv] = M[piv], M[c]
    for i in range(5):
        if i != c and M[i][c] != 0:
            f = M[i][c] / M[c][c]; M[i] = [a - f * b for a, b in zip(M[i], M[c])]
w = [M[i][5] / M[i][i] for i in range(5)]
if not all(x > 0 for x in w): fail('barycentric weights not all positive')
for u in U[5:]:
    if not sum(v * v for v in u) < R2: fail('pool point not strictly inside the ball')
far = {}
for W in fam:
    S = sorted(set(range(5)) | set(W))
    for a, b in itertools.combinations(S, 2):
        dd = d2(U[a], U[b])
        if dd > 1: fail('witness set not admissible (distance > 1)')
        far[(a, b)] = dd >= T2
print('geometry OK: %d witness sets, pool %d, R = %s, T^2 = %s, weights %s' % (len(fam), len(U), R2, T2, [round(float(x), 4) for x in w]), flush=True)
import cvc5.pythonic as cp
s = cp.Solver(); used = sorted(set(range(5)) | set(u for W in fam for u in W))
g = {u: [cp.Real('g_%d_%d' % (u, k)) for k in range(5)] for u in used}
for i, W in enumerate(fam):
    S = sorted(set(range(5)) | set(W)); b = [cp.Real('b_%d_%d' % (i, k)) for k in range(5)]
    x = {u: [cp.Bool('x_%d_%d_%d' % (i, u, k)) for k in range(5)] for u in S}
    for u in S:
        s.add(cp.Or(*x[u]))
        for k in range(5):
            s.add(cp.Implies(x[u][k], cp.And(*[g[u][k] + b[k] >= g[u][l] + b[l] + 1 for l in range(5) if l != k])))
    for a, bb in itertools.combinations(S, 2):
        if far[(a, bb)]:
            for k in range(5): s.add(cp.Or(cp.Not(x[a][k]), cp.Not(x[bb][k])))
res = s.check(); print('cvc5:', res)
print('E4 VERIFY OK' if str(res) == 'unsat' else 'E4 VERIFY FAIL: cvc5 did not return unsat')
