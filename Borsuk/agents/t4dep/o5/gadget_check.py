"""gadget_check.py (agent t4dep): INDEPENDENT exact re-check (Fractions only, no numpy) of every certified plain-SEP-1 gadget
(o5/gadgets/*.json: exact 'contacts', 'points', 'r', 'T').  Checks: (1) contacts: |p_a|^2 = r, pairwise <= 1, exact barycentric weights
lam > 0 with sum 1 and sum lam_a p_a = 0, the 5 x 5 system [p_a; 1] of rank 5 (affinely independent, so 0 is interior to the contact
simplex in its affine hull and the representation is unique); (2) gadget points: |x|^2 < r strictly, |x - p_a|^2 <= 1, pairwise <= 1;
(3) lists L(x) = {a : |x - p_a|^2 < T^2}; far graph |x - y|^2 >= T^2; (4) no list colouring with p_a -> a (exhaustive).
Coordinates are 4-D, or 5-D in H = {sum = 0} (then the rank test uses four coordinates; the fifth is minus their sum)."""
import sys, os, json, glob, itertools
from fractions import Fraction as Fr
def d2(u, v): return sum((a - b) ** 2 for a, b in zip(u, v))
def solve(A, b):
    n = len(A); M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = next((i for i in range(c, n) if M[i][c] != 0), None)
        if p is None: return None
        M[c], M[p] = M[p], M[c]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c] / M[c][c]; M[i] = [a - f * bb for a, bb in zip(M[i], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]
allok = True
files = sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gadgets', '*.json')))
for f in files:
    J = json.load(open(f)); P = [tuple(Fr(c) for c in p) for p in J['contacts']]; G = [tuple(Fr(c) for c in g) for g in J['points']]
    r = Fr(J['r']); T = Fr(J['T']); T2 = T * T; d = len(P[0]); O = tuple(Fr(0) for _ in range(d))
    ok = all(d2(p, O) == r for p in P) and all(d2(p, q) <= 1 for p, q in itertools.combinations(P, 2))
    if d == 5: ok &= all(sum(p) == 0 for p in P) and all(sum(g) == 0 for g in G)
    A = [[P[a][i] for a in range(5)] for i in range(4)] + [[Fr(1)] * 5]
    lam = solve(A, [Fr(0)] * 4 + [Fr(1)])
    ok &= lam is not None and all(l > 0 for l in lam) and all(sum(lam[a] * P[a][i] for a in range(5)) == 0 for i in range(d))
    ok &= all(d2(g, O) < r for g in G) and all(d2(g, p) <= 1 for g in G for p in P) and all(d2(g, h) <= 1 for g, h in itertools.combinations(G, 2))
    L = [[a for a in range(5) if d2(g, P[a]) < T2] for g in G]
    E = [(i, j) for i, j in itertools.combinations(range(len(G)), 2) if d2(G[i], G[j]) >= T2]
    colourable = any(all(c[i] != c[j] for i, j in E) for c in itertools.product(*L))
    good = ok and not colourable; allok &= good
    print('%-26s T %-8s r %.6f  points %2d + 5 contacts  min weight %.3g  admissible %s  SEP-1 colourable %s  => %s' % (
        os.path.basename(f), T, float(r), len(G), float(min(lam)) if lam else -1, ok, colourable, 'CERTIFIED' if good else 'FAIL'))
print('ALL %d GADGETS CERTIFIED' % len(files) if allok else 'SOME GADGET FAILED')
