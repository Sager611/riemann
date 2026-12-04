"""sdpbar_verify.py (agent geo5): EXACT check (Fractions only) of an SDP-barrier certificate certs/sdpbar_*.json:
a point set in R^d (d >= 5) with five contacts p_a on the sphere |p|^2 = r (r rational), pairwise contact distances in [1/2, 1],
contacts affinely independent with 0 = sum lam_a p_a for an exact lam > 0 (unique up to scale), every point strictly inside the
ball, all pairwise distances <= 1, every listed edge and far relation at squared distance >= T^2, and the list system has NO
colouring: contacts p_a -> a; point i gets a colour in [5] - F(i); edges bichromatic (exhaustive search).  Usage: sdpbar_verify.py FILE"""
import sys, json, itertools
from fractions import Fraction as Fr


def d2(u, v): return sum((a - b) ** 2 for a, b in zip(u, v))


def solve_lin(A, b):
    """exact Gaussian elimination; A list of rows (Fractions), returns x or None (singular)"""
    n = len(A); M = [row[:] + [bb] for row, bb in zip(A, b)]
    for c in range(n):
        piv = next((i for i in range(c, n) if M[i][c] != 0), None)
        if piv is None: return None
        M[c], M[piv] = M[piv], M[c]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c] / M[c][c]; M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]


D = json.load(open(sys.argv[1]))
T2 = Fr(D['T']) ** 2; r = Fr(D['r']); d = D['dim']
C = [[Fr(x) for x in c] for c in D['contacts']]; P = [[Fr(x) for x in p] for p in D['points']]
assert all(len(c) == d for c in C) and all(len(p) == d for p in P)
ok = True
def chk(cond, msg):
    global ok
    if not cond: ok = False; print('FAIL', msg)
for a in range(5): chk(sum(x * x for x in C[a]) == r, 'contact %d not on sphere' % a)
for a in range(5):
    for b in range(a + 1, 5):
        q = d2(C[a], C[b]); chk(Fr(1, 4) <= q <= 1, 'contact pair %d %d squared distance %s' % (a, b, float(q)))
# balance: lam with sum lam_a p_a = 0, sum lam = 1; contacts span a 4-dim space -> pick 4 independent coordinates + sum row
rows = [[C[a][j] for a in range(5)] for j in range(d)] + [[Fr(1)] * 5]
rhs = [Fr(0)] * d + [Fr(1)]
# choose 5 independent rows among them containing the sum row
lam = None
for js in itertools.combinations(range(d), 4):
    A = [rows[j] for j in js] + [rows[-1]]; b = [rhs[j] for j in js] + [rhs[-1]]
    x = solve_lin(A, b)
    if x is not None: lam = x; break
chk(lam is not None, 'no balance solution')
if lam is not None:
    chk(all(all(sum(lam[a] * C[a][j] for a in range(5)) == 0 for j in range(d)) for _ in [0]), 'balance fails in some coordinate')
    chk(all(l > 0 for l in lam), 'lam not positive: %s' % [float(l) for l in lam])
    # affine independence: the 4 vectors p_a - p_4 (a < 4) have a nonzero 4x4 minor
    Mv = [[C[a][j] - C[4][j] for j in range(d)] for a in range(4)]
    indep = any(solve_lin([[Mv[a][j] for a in range(4)] for j in js], [Fr(0)] * 4) is not None for js in itertools.combinations(range(d), 4))
    chk(indep, 'contacts affinely dependent')
for i, p in enumerate(P): chk(sum(x * x for x in p) < r, 'point %d not strictly inside' % i)
allpts = C + P
for u in range(len(allpts)):
    for v in range(u + 1, len(allpts)): chk(d2(allpts[u], allpts[v]) <= 1, 'pair %d %d > 1' % (u, v))
for i, j in D['edges']: chk(d2(P[i], P[j]) >= T2, 'edge %d %d not far' % (i, j))
for i, Fi in enumerate(D['F']):
    for a in Fi: chk(d2(P[i], C[a]) >= T2, 'point %d not far from contact %d' % (i, a))
k = len(P); L = [[c for c in range(5) if c not in D['F'][i]] for i in range(k)]
col = sum(1 for cc in itertools.product(*L) if all(cc[i] != cc[j] for i, j in D['edges']))
chk(col == 0, 'list system has %d colourings' % col)
print('lam', [str(l) for l in lam] if lam else None)
print('min far squared distance - T^2 =', float(min([d2(P[i], P[j]) for i, j in D['edges']] + [d2(P[i], C[a]) for i in range(k) for a in D['F'][i]]) - T2))
print('VERIFIED' if ok else 'NOT VERIFIED', sys.argv[1], 'dim', d)

