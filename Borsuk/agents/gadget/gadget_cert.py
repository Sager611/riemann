#!/usr/bin/env python3
"""gadget_cert.py — independent exact verification + SAT/DRAT certificate for the gadget in gadget_K.json.

1. Re-implements Q(sqrt5) arithmetic and the inner product of the model (it does not import gadget_K.py); recomputes all
   squared distances from the stored point data, checks they equal the stored ones, that all are <= 1 (diameter 1), and
   classifies unit pairs (edges).
2. Checks the 8-dimensional model is a Euclidean space (positive definite Gram on the 8 basis directions, exact
   Sylvester criterion) and that every point lies in it (sum t = 0).
3. Clique number (exact, Bron–Kerbosch): must be <= 8 (K_9-free).
4. SAT: (a) the diameter graph is 9-colourable (witness checked); (b) for each pair {w_i, w_j} there is a 9-colouring with
   c(w_i) = c(w_j) (witnesses checked); (c) c(w1) = c(w2) = c(w3) is UNSAT: CNF written, kissat proof, drat-trim check.
Usage: gadget_cert.py   (run from the repo root; uses [local file], drat-trim/drat-trim)
"""
import os as _paths_os
import json, sys, os, subprocess, itertools, math
from fractions import Fraction as Fr

def F(s): return Fr(s)
class Q5:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=0): s.a = Fr(a); s.b = Fr(b)
    def __add__(s, o): return Q5(s.a + o.a, s.b + o.b)
    def __sub__(s, o): return Q5(s.a - o.a, s.b - o.b)
    def __mul__(s, o): return Q5(s.a * o.a + 5 * s.b * o.b, s.a * o.b + s.b * o.a)
    def __eq__(s, o): return s.a == o.a and s.b == o.b
    def sgn(s):
        a, b = s.a, s.b
        if a == 0 and b == 0: return 0
        if a >= 0 and b >= 0: return 1
        if a <= 0 and b <= 0: return -1
        lhs, rhs = a * a, 5 * b * b
        if a > 0: return 1 if lhs > rhs else -1
        return 1 if rhs > lhs else -1
    def __float__(s): return float(s.a) + float(s.b) * math.sqrt(5)
def q(pair): return Q5(F(pair[0]), F(pair[1]))
ZERO = Q5(0); ONE = Q5(1)
Hh = Q5(Fr(1, 12), Fr(1, 10))             # (5 + 6 sqrt5)/60
r2 = Q5(Fr(1, 2), Fr(-1, 10))              # (5 - sqrt5)/10
c72 = Q5(Fr(-1, 4), Fr(1, 4))              # cos 72 deg
Gp = [[r2, r2 * c72], [r2 * c72, r2]]
data = json.load(open('Borsuk/agents/gadget/gadget_K.json'))
names = data['names']; P = data['points']; n = len(P)
assert len(P) == 14 and names == ['e%d' % i for i in range(6)] + ['c%d' % k for k in range(5)] + ['w1', 'w2', 'w3']
for p in P:
    assert len(p['t']) == 6 and len(p['P']) == 2 and len(p['mu']) == 2
pts = [{'t': [q(v) for v in p['t']], 'mu': q(p['mu']), 'P': [q(v) for v in p['P']]} for p in P]
for p in pts:
    s = ZERO
    for v in p['t']: s = s + v
    assert s == ZERO, 'sum t != 0'
def ip(x, y):
    s = ZERO
    for a, b in zip(x['t'], y['t']): s = s + a * b
    s = s * Q5(2) + x['mu'] * y['mu'] * Hh
    for i in range(2):
        for j in range(2):
            s = s + x['P'][i] * Gp[i][j] * y['P'][j]
    return s
# 2. positive definiteness of the model: U-part 2 sum t t' on {sum t = 0} (PD: 2*identity restricted), F-part diag(Hh, Gp):
assert Hh.sgn() > 0 and r2.sgn() > 0 and (r2 * r2 - r2 * c72 * r2 * c72).sgn() > 0
D2 = [[None] * n for _ in range(n)]
for a in range(n):
    for b in range(n):
        D2[a][b] = ip(pts[a], pts[a]) + ip(pts[b], pts[b]) - Q5(2) * ip(pts[a], pts[b])
        assert D2[a][b] == q(data['squared_distances'][a][b]), ('stored distance mismatch', a, b)
assert all((D2[a][b] - ONE).sgn() <= 0 for a in range(n) for b in range(n)), 'a squared distance exceeds 1'
assert all(D2[a][b].sgn() > 0 for a in range(n) for b in range(n) if a != b), 'coincident points'
edges = [(a, b) for a in range(n) for b in range(a + 1, n) if D2[a][b] == ONE]
assert sorted(map(tuple, data['edges'])) == edges, 'edge list mismatch'
# the edges are exactly the designed ones: E clique, E-C complete, pentagram k ~ k+2, w_i ~ C and w_i ~ E_i
iE, iC = list(range(6)), list(range(6, 11))
design = {(a, b) for a in iE for b in iE if a < b} | {(a, b) for a in iE for b in iC}
design |= {tuple(sorted((6 + k, 6 + (k + 2) % 5))) for k in range(5)}
for i in range(3):
    w = 11 + i
    design |= {(c, w) for c in iC} | {(2 * i, w), (2 * i + 1, w)}
assert set(edges) == design, 'edges differ from the designed graph'
# exact margin: every non-edge has squared distance <= 873/1000
assert all((D2[a][b] - Q5(Fr(873, 1000))).sgn() <= 0 for a in range(n) for b in range(a + 1, n) if (a, b) not in design)
# rank 8: E spans the 5-dim U-part (t-vectors of e_0..e_4 are independent in {sum t = 0}); C spans the 3-dim F-part
# (c_k = g + p_k: mean of C is g (sum of p_k = 0 for the regular pentagon), and p_0, p_1 are independent)
for k in range(5):
    assert pts[6 + k]['mu'] == ONE and all(v == ZERO for v in pts[6 + k]['t'])
sp0, sp1 = ZERO, ZERO
for k in range(5):
    sp0 = sp0 + pts[6 + k]['P'][0]; sp1 = sp1 + pts[6 + k]['P'][1]
assert sp0 == ZERO and sp1 == ZERO, 'pentagon in-plane parts do not sum to 0'
assert pts[6]['P'][0] == ONE and pts[6]['P'][1] == ZERO and pts[7]['P'][0] == ZERO and pts[7]['P'][1] == ONE
for j in range(5):
    assert pts[j]['mu'] == ZERO and pts[j]['P'][0] == ZERO and pts[j]['P'][1] == ZERO
    assert pts[j]['t'][j] == Q5(Fr(5, 12)) and all(pts[j]['t'][l] == Q5(Fr(-1, 12)) for l in range(6) if l != j)
adj = {a: set() for a in range(n)}
for a, b in edges: adj[a].add(b); adj[b].add(a)
best = []
def bk(R, Pset, X):
    global best
    if not Pset and not X:
        if len(R) > len(best): best = R[:]
        return
    for v in list(Pset):
        bk(R + [v], Pset & adj[v], X & adj[v]); Pset = Pset - {v}; X = X | {v}
bk([], set(range(n)), set())
omega = len(best)
assert (n, len(edges), omega) == (14, 71, 8), (n, len(edges), omega)
# 4. SAT
K = 9
def var(v, c): return v * K + c + 1
def base_cnf():
    cl = []
    for v in range(n):
        cl.append([var(v, c) for c in range(K)])
        for c1 in range(K):
            for c2 in range(c1 + 1, K): cl.append([-var(v, c1), -var(v, c2)])   # exactly one colour
    for a, b in edges:
        for c in range(K): cl.append([-var(a, c), -var(b, c)])
    return cl
def write(cl, path):
    with open(path, 'w') as f:
        f.write('p cnf %d %d\n' % (n * K, len(cl)))
        for c in cl: f.write(' '.join(map(str, c)) + ' 0\n')
TOOLS = (_paths_os.environ.get('RIEMANN_PATH_1979AD439A', 'input-1979ad439a'))
KISSAT = TOOLS + '/kissat/build/kissat'
DRAT = TOOLS + '/drat-trim/drat-trim'
OUT = 'Borsuk/agents/gadget/cert'
os.makedirs(OUT, exist_ok=True)
def solve(cl, tag, proof=False):
    path = '%s/%s.cnf' % (OUT, tag); write(cl, path)
    if proof and os.path.exists('%s/%s.drat' % (OUT, tag)):
        os.remove('%s/%s.drat' % (OUT, tag))
    args = [KISSAT, '-q', path]
    if proof: args = [KISSAT, '-q', '--no-binary', path, '%s/%s.drat' % (OUT, tag)]
    r = subprocess.run(args, capture_output=True, text=True)
    assert r.returncode in (10, 20), ('kissat exit code', r.returncode)
    lines = r.stdout.split('\n')
    status = [l for l in lines if l.startswith('s ')]
    assert status and ((status[0] == 's SATISFIABLE' and r.returncode == 10) or
                       (status[0] == 's UNSATISFIABLE' and r.returncode == 20)), ('status/exit mismatch', status, r.returncode)
    model = set()
    for l in lines:
        if l.startswith('v '): model |= {int(x) for x in l[2:].split() if int(x) > 0}
    return (status[0] if status else 's ?'), model, path
def check_colouring(model, eqpairs=()):
    col = {}
    for v in range(n):
        cs = [c for c in range(K) if var(v, c) in model]
        assert cs, 'vertex without colour'; col[v] = cs[0]
    assert all(col[a] != col[b] for a, b in edges)
    assert all(col[a] == col[b] for a, b in eqpairs)
    return col
iw = [names.index('w1'), names.index('w2'), names.index('w3')]
res = {'points': n, 'edges': len(edges), 'clique number': omega, 'max clique': [names[v] for v in sorted(best)]}
st, model, _ = solve(base_cnf(), 'colourable')
assert st == 's SATISFIABLE'; col = check_colouring(model); res['9-colourable (witness checked)'] = True
for i, j in itertools.combinations(range(3), 2):
    cl = base_cnf() + [[-var(iw[i], c), var(iw[j], c)] for c in range(K)]
    st, model, _ = solve(cl, 'pair_%d%d' % (i + 1, j + 1))
    assert st == 's SATISFIABLE', st
    check_colouring(model, [(iw[i], iw[j])])
    res['c(w%d) = c(w%d) possible (witness checked)' % (i + 1, j + 1)] = True
cl = base_cnf() + [[-var(iw[0], c), var(iw[1], c)] for c in range(K)] + [[-var(iw[0], c), var(iw[2], c)] for c in range(K)]
st, _, path = solve(cl, 'triple_equal', proof=True)
assert st == 's UNSATISFIABLE', st
res['c(w1)=c(w2)=c(w3) kissat'] = st
dtr = subprocess.run([DRAT, path, '%s/triple_equal.drat' % OUT], capture_output=True, text=True)
dt = dtr.stdout
assert dtr.returncode == 0, ('drat-trim exit code', dtr.returncode)
assert any(l.strip() == 's VERIFIED' for l in dt.split('\n')), dt[-500:]
res['drat-trim'] = 's VERIFIED'
res['exact non-edge bound'] = 'all non-edges have squared distance <= 873/1000'
res['ALL CHECKS PASSED'] = True
print(json.dumps(res, indent=1))
