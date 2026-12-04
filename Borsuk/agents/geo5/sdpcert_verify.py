"""sdpcert_verify.py (agent geo5): independent EXACT verifier of sdpcert.py certificates (Fractions only; shares no code).
Checks: (1) the leaf paths form a complete bisection tree of the root box lam in [0, 2/5]^5, r in [R1, R2] (every internal node has
both children for one split dimension); (2) 'empty' leaves: sum of lower bounds > 1 or sum of upper bounds < 1 (no weight vector
with sum 1); (3) 'cert' leaves: with the multipliers, M = sum mu_i A_i is positive definite (exact LDL), kappa = 0, beta < 0, all
inequality multipliers >= 0, where the constraints are rebuilt here from the system, the box and T (see sdpcert.py docstring).
Conclusion when VERIFIED: for every r in [R1, R2] and every lam (sum 1, 0 <= lam_a <= 2/5) the Gram relaxation is infeasible, so the
system has no realisation in any dimension (contacts on |p|^2 = r with sum lam_a p_a = 0, pairwise contact distances in [1/2, 1],
points in the ball, all distances <= 1, edges and far relations >= T).  Usage: sdpcert_verify.py CERT.json"""
import sys, json
from fractions import Fraction as Fr

D = json.load(open(sys.argv[1]))
S = D['system']; k = S['k']; n = 5 + k; T2 = Fr(D['T']) ** 2; R1 = Fr(D['R1']); R2 = Fr(D['R2'])
assert D['status'] == 'DONE'


def box_of(path):
    l = [Fr(0)] * 5; u = [Fr(2, 5)] * 5; r1, r2 = R1, R2
    for d, side in path:
        if d < 5:
            mid = (l[d] + u[d]) / 2
            if side == 0: u[d] = mid
            else: l[d] = mid
        else:
            mid = (r1 + r2) / 2
            if side == 0: r2 = mid
            else: r1 = mid
    return l, u, r1, r2


def constraint(name, l, u, r1, r2):
    """returns (matrix entries dict {(i,j): coeff of G_ij counting both (i,j),(j,i) as one symmetric entry}, c, b, kind)"""
    def dist(p, q): return {(p, p): Fr(1), (q, q): Fr(1), (min(p, q), max(p, q)): Fr(-2)}
    def ng(A): return {x: -y for x, y in A.items()}
    if name[0] == 'E': a = int(name[1:]); return {(a, a): Fr(1)}, Fr(-1), Fr(0), 'eq'
    if name[0] == 'P': v = int(name[1:]); assert 5 <= v < n; return {(v, v): Fr(1)}, Fr(-1), Fr(0), 'le'
    if name == 'R1': return {}, Fr(-1), -r1, 'le'
    if name == 'R2': return {}, Fr(1), r2, 'le'
    if name == 'Z':
        c = [(l[a] + u[a]) / 2 for a in range(5)]; h = sum((u[a] - l[a]) / 2 for a in range(5)); A = {}
        for a in range(5):
            for b in range(a, 5): A[(a, b)] = c[a] * c[b] * (1 if a == b else 2)
        return A, Fr(0), r2 * h * h, 'le'
    if name[0] == 'D':
        p, q = map(int, name[1:].split('_')); assert 0 <= p < q < n; return dist(p, q), Fr(0), Fr(1), 'le'
    if name[0] == 'S':
        a, b = map(int, name[1:].split('_')); assert 0 <= a < b < 5; return ng(dist(a, b)), Fr(0), Fr(-1, 4), 'le'
    if name.startswith('Fe'):
        i, j = map(int, name[2:].split('_')); assert [i, j] in S['edges']; return ng(dist(5 + i, 5 + j)), Fr(0), -T2, 'le'
    if name.startswith('Ff'):
        i, a = map(int, name[2:].split('_')); assert a in S['F'][i]; return ng(dist(5 + i, a)), Fr(0), -T2, 'le'
    raise ValueError(name)


def pd(M):
    A = [row[:] for row in M]; m = len(A)
    for i in range(m):
        if A[i][i] <= 0: return False
        for j in range(i + 1, m):
            if A[j][i] != 0:
                f = A[j][i] / A[i][i]
                for c in range(i, m): A[j][c] -= f * A[i][c]
    return True


# (1) tree completeness
tree = {}
paths = [tuple(map(tuple, L['path'])) for L in D['leaves']]
assert len(set(paths)) == len(paths), 'duplicate leaf'
pset = set(paths)
def complete(prefix):
    if prefix in pset: return True
    kids = [p for p in paths if len(p) > len(prefix) and p[:len(prefix)] == prefix]
    if not kids: return False
    d = kids[0][len(prefix)][0]
    if any(p[len(prefix)][0] != d for p in kids): return False
    return complete(prefix + ((d, 0),)) and complete(prefix + ((d, 1),))
sys.setrecursionlimit(100000)
ok_tree = complete(())
bad = 0; ncert = 0; nempty = 0
for L in D['leaves']:
    l, u, r1, r2 = box_of(L['path'])
    if L['type'] == 'empty':
        nempty += 1
        if not (sum(l) > 1 or sum(u) < 1): bad += 1; print('BAD empty leaf', L['path'])
        continue
    ncert += 1
    M = [[Fr(0)] * n for _ in range(n)]; kap = Fr(0); beta = Fr(0); okm = True
    for name, xs in L['mult'].items():
        x = Fr(xs); A, c, b, kind = constraint(name, l, u, r1, r2)
        if kind == 'le' and x < 0: okm = False
        for (i, j), v in A.items():
            if i == j: M[i][i] += x * v
            else: M[i][j] += x * v / 2; M[j][i] += x * v / 2
        kap += x * c; beta += x * b
    if not (okm and kap == 0 and beta < 0 and pd(M)): bad += 1; print('BAD cert leaf', L['path'], okm, kap, float(beta))
print('tree complete' if ok_tree else 'TREE INCOMPLETE', '| cert leaves', ncert, '| empty leaves', nempty, '| bad', bad)
print('VERIFIED' if ok_tree and bad == 0 else 'NOT VERIFIED', sys.argv[1], 'system', S['F'], S['edges'], 'T', D['T'], 'r in', D['R1'], D['R2'])

