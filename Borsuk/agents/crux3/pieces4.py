#!/usr/bin/env python3
"""pieces4.py (agent crux3): natural pieces of a four-contact outer body Omega (contacts + frame z <= ZT) defined by the signs of
the barycentric coordinates mu (H-projection w.r.t. the contact tetrahedron) and of z:
  P+-  : mu >= 0 (over the tetrahedron), +-z >= 0
  F_i+-: mu_i <= 0, other mu >= 0 (beyond face i)           E_ij+-: mu_i, mu_j <= 0, others >= 0 (beyond the opposite edge)
Prints piece diameters and the conflict pairs (pieces with a pair at distance >= THR), multistart SLSQP.  Saves a JSON table.
Usage: pieces4.py INST.json NS THR OUT.json"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NS = int(sys.argv[2]); THR = float(sys.argv[3]); OUT = sys.argv[4]
P = np.array(inst['centers']); r = inst['r']; ZT = 0.5; rng = np.random.default_rng(0)
Minv = np.linalg.inv(np.vstack([P[:, :3].T, np.ones(4)]))
def mu(v): return Minv @ np.r_[v[:3], 1.0]
def body(v): return np.r_[r - v @ v, 1 - np.sum((P - v) ** 2, 1), ZT - v[3]]
pieces = {}
for sgn, nm in ((1, '+'), (-1, '-')):
    pieces['P' + nm] = (lambda v, s=sgn: np.r_[mu(v), s * v[3]])
    for i in range(4):
        pieces['F%d%s' % (i, nm)] = (lambda v, i=i, s=sgn: np.r_[-mu(v)[i], np.delete(mu(v), i), s * v[3]])
    for i, j in itertools.combinations(range(4), 2):
        pieces['E%d%d%s' % (i, j, nm)] = (lambda v, i=i, j=j, s=sgn: np.r_[-mu(v)[i], -mu(v)[j], np.delete(mu(v), [i, j]), s * v[3]])
# nonempty check + sample points per piece
samples = {}
X = rng.normal(size=(60000, 4)) * 0.35
X = X[[np.min(body(x)) >= 0 for x in X]]
# add boundary points (rays) so that extreme points are represented
d = rng.normal(size=(40000, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); sc = np.full(len(d), np.sqrt(r))
for p in P:
    dp = d @ p; sc = np.minimum(sc, dp + np.sqrt(dp * dp + 1 - p @ p))
dn = d[:, 3]; pos = dn > 1e-12; sc[pos] = np.minimum(sc[pos], ZT / dn[pos])
X = np.vstack([X, d * sc[:, None] * (1 - 1e-9)])
for k, f in pieces.items():
    samples[k] = X[[np.min(f(x)) >= 0 for x in X]]
names = [k for k in pieces if len(samples[k]) > 0]
print('nonempty pieces', len(names), {k: len(samples[k]) for k in names})
def maxdist(a, b, ns=NS):
    fa, fb = pieces[a], pieces[b]; A, B = samples[a], samples[b]
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[body(z[:4]), body(z[4:]), fa(z[:4]), fb(z[4:])]}]
    DD = np.sum(A ** 2, 1)[:, None] + np.sum(B ** 2, 1)[None] - 2 * A @ B.T
    best = 0.0
    for t in np.argsort(DD.ravel())[::-1][:ns]:
        ia, ib = divmod(int(t), len(B)); z0 = np.r_[A[ia], B[ib]]
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 400, 'ftol': 1e-13})
        if np.min(cons[0]['fun'](res.x)) > -1e-9: best = max(best, float(np.sqrt(-res.fun)))
    return best
table = {}
for a, b in itertools.combinations_with_replacement(names, 2):
    table[a + '|' + b] = maxdist(a, b)
print('piece diameters:', {k: round(table[k + '|' + k], 4) for k in names})
conf = [(k, round(v, 4)) for k, v in table.items() if v >= THR and k.split('|')[0] != k.split('|')[1]]
print('conflicts (distance >= %.3f) between different pieces: %d' % (THR, len(conf)))
for k, v in sorted(conf, key=lambda t: -t[1]): print('  ', k, v)
json.dump({'names': names, 'table': table}, open(OUT, 'w'))
