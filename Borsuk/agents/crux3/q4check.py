#!/usr/bin/env python3
"""q4check.py (agent crux3): Lemma Q4 (vertical separation over the contact tetrahedron).
(1) identity check on random pairs; (2) diameters of the prism halves P+ = Omega cap (T x [0, inf)), P- (T x (-inf, 0]), T = conv(q_i)
in H, by multistart SLSQP; (3) diameter of each bulge B_i = Omega cap {mu_i < 0} and of its upper/lower halves.
Usage: q4check.py INST.json [NS]"""
import sys, json, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NS = int(sys.argv[2]) if len(sys.argv) > 2 else 20
P = np.array(inst['centers']); r = inst['r']; Q = P[:, :3]; rng = np.random.default_rng(0)
ZT = 0.5
M = np.vstack([Q.T, np.ones(4)])                        # mu = M^{-1} [y; 1]
Minv = np.linalg.inv(M)
def mu(v): return Minv @ np.r_[v[:3], 1.0]
S = 1 - np.sum((Q[:, None] - Q[None]) ** 2, 2)           # s_ij (s_ii = 1)
# (1) identity
errs = []
for _ in range(2000):
    x = rng.normal(size=4) * 0.4; d = rng.normal(size=4); d /= np.linalg.norm(d); xp = x + d   # |x - xp| = 1
    m1, m2 = mu(x), mu(xp); de, dep = r - x @ x, r - xp @ xp
    off = np.sum(np.outer(m1, m2) * S) - np.sum(m1 * m2)      # sum_{i != j} mu_i mu'_j s_ij
    rhs = -0.5 * (m1 @ m2 + off + de + dep)
    errs.append(abs(x[3] * xp[3] - rhs))
print('identity max error', max(errs))
def body(v): return np.r_[r - v @ v, 1 - np.sum((P - v) ** 2, 1), ZT - v[3]]
def maxpair(extra, ns=NS):
    cons = [{'type': 'ineq', 'fun': lambda z: np.r_[body(z[:4]), body(z[4:]), extra(z[:4]), extra(z[4:])]}]
    best, bz = 0.0, None
    for _ in range(ns):
        z0 = rng.normal(size=8) * 0.3
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-13})
        if np.min(cons[0]['fun'](res.x)) > -1e-9 and -res.fun > best: best, bz = -res.fun, res.x
    return np.sqrt(best), bz
print('r %.5f  s_ij offdiag %s' % (r, np.round(S[np.triu_indices(4, 1)], 4).tolist()))
d, bz = maxpair(lambda v: np.r_[mu(v), v[3]]); print('diam P+ (prism, z >= 0): %.5f' % d, np.round(bz, 3).tolist())
d, bz = maxpair(lambda v: np.r_[mu(v), -v[3]]); print('diam P- (prism, z <= 0): %.5f' % d, np.round(bz, 3).tolist())
for i in range(4):
    out = []
    for nm, f in (('all', lambda v, i=i: np.r_[-mu(v)[i]]), ('up', lambda v, i=i: np.r_[-mu(v)[i], v[3]]), ('down', lambda v, i=i: np.r_[-mu(v)[i], -v[3]])):
        d, _ = maxpair(f); out.append('%s %.4f' % (nm, d))
    print('bulge B_%d (mu_%d <= 0):' % (i, i), ', '.join(out))
# depth range of bulges
dmin = []
for i in range(4):
    res = minimize(lambda v: mu(v)[i], np.zeros(4), constraints=[{'type': 'ineq', 'fun': body}], method='SLSQP')
    dmin.append(round(float(mu(res.x)[i]), 4))
print('min mu_i over Omega (max bulge depth):', dmin)
