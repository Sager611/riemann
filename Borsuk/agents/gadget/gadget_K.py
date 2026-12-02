#!/usr/bin/env python3
"""gadget_K.py — exact K_9-free colour-forcing gadget in R^8 over K = Q(sqrt5).

Points (14): E = e_0..e_5 (unit regular simplex K_6, centred in U = R^5), C = c_0..c_4 (regular pentagram, edges k ~ k+2,
on the latitude circle of the S^2 link of E: c_k = g + p_k, |g|^2 = Hh = (5 + 6 sqrt5)/60, <p_k, p_l> = r2 cos(72(k-l)) deg,
r2 = (5 - sqrt5)/10), and w_1, w_2, w_3 with w_i = a_i + mu_i g (adjacent to all of C) and adjacent to the pair
E_i = {e_{2i-2}, e_{2i-1}} (E_1, E_2, E_3 partition E).
Representation: a point is (t, mu, P) with t_l = <U-part, e_l> (sum t = 0), mu = coefficient of g, P = in-plane coefficient
vector w.r.t. (p_0, p_1) — all in K.  <x, y> = 2 sum t^x t^y + mu_x mu_y Hh + <P_x, P_y>_p.
Each w_i is made exact by the line-through-a-rational-point method (the vertex e_j, j not in E_i, satisfies all of w_i's
contact equations; the second intersection of a K-rational line through it with the quadric N = |w|^2 is K-rational).
Writes gadget_K.json (exact Gram data, edges) and prints the verification summary.
Usage: gadget_K.py [mu_target] [den]"""
import sys, json, math, itertools
from fractions import Fraction as Fr
sys.path.insert(0, 'Borsuk/agents/gadget')
from ansatz_exact import K   # exact Q(sqrt5) arithmetic (class K)

MU_T = float(sys.argv[1]) if len(sys.argv) > 1 else -0.22
DEN = int(sys.argv[2]) if len(sys.argv) > 2 else 1000
S5 = math.sqrt(5)
Hh = K(Fr(5, 60), Fr(6, 60)); r2 = K(Fr(1, 2), Fr(-1, 10))
cos72 = K(Fr(-1, 4), Fr(1, 4)); cos144 = K(Fr(-1, 4), Fr(-1, 4))
R2 = Fr(5, 12)
def cosk(dk):
    dk %= 5
    return K(1) if dk == 0 else (cos72 if dk in (1, 4) else cos144)
# in-plane basis p_0, p_1: Gram [[r2, r2 cos72], [r2 cos72, r2]]; p_{k+1} = 2cos72 p_k - p_{k-1}
pc = [[K(1), K(0)], [K(0), K(1)]]
for k in range(2, 5):
    pc.append([2 * cos72 * pc[k - 1][0] - pc[k - 2][0], 2 * cos72 * pc[k - 1][1] - pc[k - 2][1]])
Gp = [[r2, r2 * cos72], [r2 * cos72, r2]]
def ipP(A, B):
    return sum((A[i] * Gp[i][j] * B[j] for i in range(2) for j in range(2)), K(0))
# sanity: <p_k, p_l> = r2 cos(72(k-l))
for k in range(5):
    for l in range(5):
        assert ipP(pc[k], pc[l]) == r2 * cosk(k - l), (k, l)

def pt(t, mu, P):
    return {'t': [K(x) if not isinstance(x, K) else x for x in t], 'mu': mu if isinstance(mu, K) else K(mu), 'P': P}
def ip(x, y):
    return 2 * sum((a * b for a, b in zip(x['t'], y['t'])), K(0)) + x['mu'] * y['mu'] * Hh + ipP(x['P'], y['P'])
def d2(x, y):
    return ip(x, x) + ip(y, y) - 2 * ip(x, y)

zero6 = [K(0)] * 6
E = [pt([Fr(5, 12) if l == j else Fr(-1, 12) for l in range(6)], 0, [K(0), K(0)]) for j in range(6)]
C = [pt(zero6, 1, pc[k]) for k in range(5)]
for j in range(6):
    for l in range(j + 1, 6): assert d2(E[j], E[l]) == K(1)
    for c in C: assert d2(E[j], c) == K(1)
for k in range(5):
    for l in range(k + 1, 5):
        dd = d2(C[k], C[l])
        if (l - k) % 5 in (2, 3): assert dd == K(1), (k, l, dd)
        else: assert (dd - K(1)).sign() < 0, (k, l, dd)

# numerical target from the symmetric ansatz (ansatz.py)
Hf = float(Hh); kap = MU_T * Hf - 1 / 12
Na = 5 / 12 + Hf * (2 * MU_T - MU_T ** 2)
D = Na / 2 - 3 * kap ** 2
assert D > 0
x = (-kap + math.sqrt(D)) / 2; y = -kap - x
targets = [[kap, kap, x, x, y, y], [y, y, kap, kap, x, x], [x, x, y, y, kap, kap]]

def exact_w(i):
    pair = [2 * i, 2 * i + 1]
    j0 = [j for j in range(6) if j not in pair][0]
    t0 = [Fr(5, 12) if l == j0 else Fr(-1, 12) for l in range(6)]
    N0 = Fr(5, 12)
    tt = targets[i]; Nt = 2 * sum(v * v for v in tt) + MU_T ** 2 * Hf
    dN = Fr(round((Nt - float(N0)) * DEN), DEN)
    dt = [None] * 6
    for l in pair: dt[l] = dN / 2
    free = [l for l in range(6) if l not in pair]
    for l in free[:-1]:
        dt[l] = Fr(round((tt[l] - float(t0[l])) * DEN), DEN)
    dt[free[-1]] = -sum(dt[l] for l in range(6) if l != free[-1])
    dmu = K(dN) / (2 * Hh)
    s = (K(dN) - 4 * K(sum(a * b for a, b in zip(t0, dt)))) / (K(2 * sum(v * v for v in dt)) + dmu * dmu * Hh)
    t = [K(t0[l]) + s * K(dt[l]) for l in range(6)]
    mu = s * dmu
    return pt(t, mu, [K(0), K(0)])
W = [exact_w(i) for i in range(3)]
P = E + C + W
names = ['e%d' % j for j in range(6)] + ['c%d' % k for k in range(5)] + ['w1', 'w2', 'w3']
n = len(P)
D2 = [[d2(P[a], P[b]) for b in range(n)] for a in range(n)]
cmp = [[(D2[a][b] - K(1)).sign() for b in range(n)] for a in range(n)]
ok_diam = all(cmp[a][b] <= 0 for a in range(n) for b in range(n))
edges = [(a, b) for a in range(n) for b in range(a + 1, n) if cmp[a][b] == 0]
# cliques
adj = {a: set() for a in range(n)}
for a, b in edges: adj[a].add(b); adj[b].add(a)
def maxclique():
    best = []
    def rec(R, Pset):
        nonlocal best
        if not Pset:
            if len(R) > len(best): best = R[:]
            return
        for v in sorted(Pset):
            rec(R + [v], Pset & adj[v]); Pset = Pset - {v}
    rec([], set(range(n)))
    return best
mc = maxclique()
contacts = {names[11 + i]: [names[z] for z in range(11) if cmp[11 + i][z] == 0] for i in range(3)}
wpairs = {('%s-%s' % (names[11 + i], names[11 + j])): float(D2[11 + i][11 + j]) for i in range(3) for j in range(i + 1, 3)}
summary = {'all squared distances <= 1 (exact)': ok_diam, 'edges': len(edges), 'clique number': len(mc),
           'max clique': [names[v] for v in mc], 'contacts': contacts, 'w pair squared distances': wpairs,
           'max non-edge squared distance': max(float(D2[a][b]) for a in range(n) for b in range(a + 1, n) if cmp[a][b] < 0),
           'min squared distance': min(float(D2[a][b]) for a in range(n) for b in range(a + 1, n)),
           'mu': [repr(w['mu']) for w in W]}
print(json.dumps(summary))
def ks(z): return [str(z.u), str(z.v)]
json.dump({'field': 'Q(sqrt5); an element is [u, v] = u + v*sqrt5',
           'model': 'point = (t in K^6 with sum 0, mu, P in K^2); <x,y> = 2 sum t_x t_y + mu_x mu_y Hh + P_x^T Gp P_y; '
                    'Hh = 1/12 + sqrt5/10, Gp = r2 [[1, cos72], [cos72, 1]], r2 = 1/2 - sqrt5/10, cos72 = (sqrt5 - 1)/4',
           'names': names,
           'points': [{'t': [ks(v) for v in p['t']], 'mu': ks(p['mu']), 'P': [ks(v) for v in p['P']]} for p in P],
           'squared_distances': [[ks(D2[a][b]) for b in range(n)] for a in range(n)],
           'edges': edges}, open('Borsuk/agents/gadget/gadget_K.json', 'w'))
