"""real_verify.py (agent geo5): EXACT verifier (Fractions only, independent of the generator) of an R^4 SEP-1c failure certificate.
Checks: dimension 4; five contacts with |p_a|^2 = r exactly; contact distances in [1/2, 1] (so SEP-1c's clusters, components of the
graph of contact pairs at distance < 1/2, are the five singletons and SEP-1c = SEP-1); 0 = sum lam_a p_a with the exact unique lam
(4 x 4 solve), all lam_a > 0 (five affinely independent contacts, circumcentre 0, minimal ball B(0, sqrt r)); every other point
strictly inside the ball (so the contacts are exactly the five sphere points); all pairwise distances <= 1 (diameter <= 1; the
maximum is reported); 3/10 <= r < 3/8; then the far graph at T: edges and far relations as listed are >= T^2; the SEP-1c lists
L(x) = {a : |x - p_a| < T} are computed from the coordinates (not from the file) and the full near-diametral graph G_T of the points
is computed; exhaustive search confirms that no list colouring exists (contacts p_a -> a, points from L(x), far pairs bichromatic).
Usage: real_verify.py CERT.json"""
import sys, json, itertools
from fractions import Fraction as Fr

D = json.load(open(sys.argv[1]))
T2 = Fr(D['T']) ** 2; r = Fr(D['r'])
C = [[Fr(x) for x in c] for c in D['contacts']]; P = [[Fr(x) for x in p] for p in D['points']]
ok = True
def need(c, msg):
    global ok
    if not c: ok = False; print('FAIL:', msg)
d2 = lambda u, v: sum((a - b) ** 2 for a, b in zip(u, v))
need(all(len(v) == 4 for v in C + P), 'dimension')
need(Fr(3, 10) <= r < Fr(3, 8), 'r range')
for a in range(5): need(sum(x * x for x in C[a]) == r, 'contact %d on sphere' % a)
cd = [d2(C[a], C[b]) for a in range(5) for b in range(a + 1, 5)]
need(all(Fr(1, 4) <= q <= 1 for q in cd), 'contact distances in [1/2, 1]: min %s max %s' % (float(min(cd)), float(max(cd))))
# lam: solve sum_{a<4} lam_a (p_a - p_4) = -p_4 ... i.e. sum lam_a p_a = 0, sum lam = 1
A = [[C[a][j] - C[4][j] for a in range(4)] for j in range(4)]; b = [-C[4][j] for j in range(4)]
M = [row[:] + [bb] for row, bb in zip(A, b)]
for c in range(4):
    piv = next(i for i in range(c, 4) if M[i][c] != 0); M[c], M[piv] = M[piv], M[c]
    for i in range(4):
        if i != c and M[i][c] != 0:
            f = M[i][c] / M[c][c]; M[i] = [x - f * y for x, y in zip(M[i], M[c])]
lam = [M[i][4] / M[i][i] for i in range(4)]; lam.append(1 - sum(lam))
need(all(sum(lam[a] * C[a][j] for a in range(5)) == 0 for j in range(4)), 'balance')
need(all(l > 0 for l in lam), 'lam > 0')
for i, p in enumerate(P): need(sum(x * x for x in p) < r, 'point %d strictly inside' % i)
allp = C + P; dmax = max(d2(allp[u], allp[v]) for u in range(len(allp)) for v in range(u + 1, len(allp)))
need(dmax <= 1, 'diameter <= 1 (max squared distance %s)' % float(dmax))
k = len(P)
far = {(i, j) for i in range(k) for j in range(i + 1, k) if d2(P[i], P[j]) >= T2}
L = [[a for a in range(5) if d2(P[i], C[a]) < T2] for i in range(k)]
for i, j in D['edges']: need((min(i, j), max(i, j)) in far, 'listed edge %d %d far' % (i, j))
for i, Fi in enumerate(D['F']):
    for a in Fi: need(a not in L[i], 'listed far relation %d %d' % (i, a))
nsol = sum(1 for cc in itertools.product(*L) if all(cc[i] != cc[j] for i, j in far))
need(nsol == 0, 'no SEP-1c colouring (found %d)' % nsol)
mf = min([d2(P[i], P[j]) for i, j in far] + [d2(P[i], C[a]) for i in range(k) for a in range(5) if a not in L[i]])
print('r = %s (~%.6f), lam ~ %s, min contact distance ~%.6f, diameter^2 ~%.9f, lists %s, far pairs %d, min far d^2 - T^2 ~%.3e' % (
    D['r'], float(r), [round(float(l), 4) for l in lam], float(min(cd)) ** 0.5, float(dmax), L, len(far), float(mf - T2)))
print('VERIFIED' if ok else 'NOT VERIFIED', sys.argv[1], 'T =', D['T'])

