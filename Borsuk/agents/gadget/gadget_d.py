#!/usr/bin/env python3
"""gadget_d.py — the Γ₈ construction in every dimension d = m + 2 (m >= 3): exact over K = Q(sqrt5).
E = unit regular K_m (t-coordinates, <x,y>_U = 2 sum t_x t_y on {sum t = 0}), C = regular pentagram on a latitude circle
of E's S^2 link: c_k = g + p_k, |g|^2 = H := (m+1)/(2m) - r2, r2 = (5 - sqrt5)/10, <p_k,p_l> = r2 cos(72(k-l)).
w_1, w_2, w_3 = a_i + mu_i g adjacent to all of C and to the blocks E_1, E_2, E_3 of a partition of E (sizes given).
Numerical target: maximise the minimum slack (non-contacts and w-pairs) over (t^i, mu_i) with the contact equations;
then each w_i is made exact by the line through a vertex e_j outside its block (exact second intersection).
Usage: gadget_d.py m b1,b2,b3 [seed] [starts] [den]   -> writes gadget_d<m+2>.json, prints summary.
"""
import sys, json, math, itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/gadget')
from ansatz_exact import K

m = int(sys.argv[1]); blocks_sz = [int(x) for x in sys.argv[2].split(',')]
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1; NS = int(sys.argv[4]) if len(sys.argv) > 4 else 20
DEN = int(sys.argv[5]) if len(sys.argv) > 5 else 4
assert sum(blocks_sz) == m and len(blocks_sz) == 3
d = m + 2
blocks = []; s = 0
for b in blocks_sz:
    blocks.append(list(range(s, s + b))); s += b
r2 = K(Fr(1, 2), Fr(-1, 10)); Hh = K(Fr(m + 1, 2 * m)) - r2
cos72 = K(Fr(-1, 4), Fr(1, 4)); cos144 = K(Fr(-1, 4), Fr(-1, 4))
R2 = Fr(m - 1, 2 * m)
def cosk(dk):
    dk %= 5
    return K(1) if dk == 0 else (cos72 if dk in (1, 4) else cos144)
pc = [[K(1), K(0)], [K(0), K(1)]]
for k in range(2, 5):
    pc.append([2 * cos72 * pc[k - 1][0] - pc[k - 2][0], 2 * cos72 * pc[k - 1][1] - pc[k - 2][1]])
Gp = [[r2, r2 * cos72], [r2 * cos72, r2]]
def ipP(A, B): return sum((A[i] * Gp[i][j] * B[j] for i in range(2) for j in range(2)), K(0))
def pt(t, mu, P): return {'t': [x if isinstance(x, K) else K(x) for x in t], 'mu': mu if isinstance(mu, K) else K(mu), 'P': P}
def ip(x, y): return 2 * sum((a * b for a, b in zip(x['t'], y['t'])), K(0)) + x['mu'] * y['mu'] * Hh + ipP(x['P'], y['P'])
def d2(x, y): return ip(x, x) + ip(y, y) - 2 * ip(x, y)
E = [pt([R2 if l == j else Fr(-1, 2 * m) for l in range(m)], 0, [K(0), K(0)]) for j in range(m)]
C = [pt([K(0)] * m, 1, pc[k]) for k in range(5)]
for j in range(m):
    for l in range(j + 1, m): assert d2(E[j], E[l]) == K(1)
    for c in C: assert d2(E[j], c) == K(1)
Hf = float(Hh); R2f = float(R2)
# numerical model: w = (t in R^m with sum 0, mu); contact eqs: t_l = mu H - 1/(2m) on block; |a|^2 = 2 sum t^2 = R2 + 2 mu H - mu^2 H
def unpack(x):
    return [(x[i * (m + 1):i * (m + 1) + m], x[i * (m + 1) + m]) for i in range(3)]
def eqs(x):
    out = []
    for i, (t, mu) in enumerate(unpack(x)):
        kap = mu * Hf - 1 / (2 * m)
        out.append(t.sum())
        out += [t[l] - kap for l in blocks[i]]
        out.append(2 * (t ** 2).sum() - (R2f + 2 * mu * Hf - mu * mu * Hf))
    return np.array(out)
def slacks(x):
    W = unpack(x); out = []
    for i, (t, mu) in enumerate(W):
        kap = mu * Hf - 1 / (2 * m)
        out += [t[l] - kap for l in range(m) if l not in blocks[i]]     # non-contacts with E (squared-distance slack / 2)
    for i, j in itertools.combinations(range(3), 2):
        (t1, m1), (t2, m2) = W[i], W[j]
        out.append(1.0 - (2 * ((t1 - t2) ** 2).sum() + (m1 - m2) ** 2 * Hf))
    return np.array(out)
rng = np.random.default_rng(seed); best = None
for st in range(NS):
    x = rng.normal(size=3 * (m + 1)) * 0.2
    for i in range(3): x[i * (m + 1) + m] = -abs(x[i * (m + 1) + m])
    x = minimize(lambda y: 1e3 * (eqs(y) ** 2).sum() + 1e3 * (np.minimum(slacks(y) - 0.01, 0) ** 2).sum(), x, method='L-BFGS-B',
                 options={'maxiter': 20000, 'ftol': 1e-16, 'gtol': 1e-12}).x
    z = np.r_[x, 0.0]
    res = minimize(lambda z: -z[-1], z, method='SLSQP', constraints=[{'type': 'eq', 'fun': lambda z: eqs(z[:-1])},
                   {'type': 'ineq', 'fun': lambda z: slacks(z[:-1]) - z[-1]}], options={'maxiter': 3000, 'ftol': 1e-14})
    x = res.x[:-1]
    if np.abs(eqs(x)).max() < 1e-9 and slacks(x).min() > 1e-6 and (best is None or slacks(x).min() > best[0]):
        best = (slacks(x).min(), x.copy())
if best is None:
    print(json.dumps({'d': d, 'blocks': blocks_sz, 'feasible': False})); sys.exit()
W = unpack(best[1])
def exact_w(i):
    t_t, mu_t = W[i]
    j0 = [j for j in range(m) if j not in blocks[i]][0]
    t0 = [R2 if l == j0 else Fr(-1, 2 * m) for l in range(m)]; N0 = R2
    Nt = 2 * float((t_t ** 2).sum()) + mu_t ** 2 * Hf
    dN = Fr(round((Nt - float(N0)) * DEN), DEN)
    dt = [None] * m
    for l in blocks[i]: dt[l] = dN / 2
    free = [l for l in range(m) if l not in blocks[i]]
    for l in free[:-1]: dt[l] = Fr(round((t_t[l] - float(t0[l])) * DEN), DEN)
    dt[free[-1]] = -sum(dt[l] for l in range(m) if l != free[-1])
    dmu = K(dN) / (2 * Hh)
    sline = (K(dN) - 4 * K(sum(a * b for a, b in zip(t0, dt)))) / (K(2 * sum(v * v for v in dt)) + dmu * dmu * Hh)
    return pt([K(t0[l]) + sline * K(dt[l]) for l in range(m)], sline * dmu, [K(0), K(0)])
Wex = [exact_w(i) for i in range(3)]
P = E + C + Wex
names = ['e%d' % j for j in range(m)] + ['c%d' % k for k in range(5)] + ['w1', 'w2', 'w3']
n = len(P)
D2 = [[d2(P[a], P[b]) for b in range(n)] for a in range(n)]
cmp_ = [[(D2[a][b] - K(1)).sign() for b in range(n)] for a in range(n)]
ok = all(cmp_[a][b] <= 0 for a in range(n) for b in range(n))
edges = [(a, b) for a in range(n) for b in range(a + 1, n) if cmp_[a][b] == 0]
iw = [m + 5 + i for i in range(3)]
contacts = {names[w]: [names[z] for z in range(m + 5) if cmp_[w][z] == 0] for w in iw}
summary = {'d': d, 'blocks': blocks, 'numeric min slack': best[0], 'all squared distances <= 1': ok, 'edges': len(edges),
           'contacts': contacts, 'w pairs': [float(D2[a][b]) for a, b in itertools.combinations(iw, 2)],
           'max non-edge': max(float(D2[a][b]) for a in range(n) for b in range(a + 1, n) if cmp_[a][b] < 0),
           'mu': [repr(w['mu']) for w in Wex]}
print(json.dumps(summary))
def ks(z): return [str(z.u), str(z.v)]
json.dump({'d': d, 'm': m, 'blocks': blocks, 'field': 'Q(sqrt5); [u, v] = u + v*sqrt5',
           'model': 'point = (t in K^m, sum 0; mu; P in K^2); <x,y> = 2 sum t t + mu mu H + P^T Gp P; H = (m+1)/(2m) - (5 - sqrt5)/10',
           'names': names, 'points': [{'t': [ks(v) for v in p['t']], 'mu': ks(p['mu']), 'P': [ks(v) for v in p['P']]} for p in P],
           'squared_distances': [[ks(D2[a][b]) for b in range(n)] for a in range(n)], 'edges': edges},
          open('Borsuk/agents/gadget/gadget_d%d.json' % d, 'w'))
