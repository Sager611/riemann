#!/usr/bin/env python3
"""crux_adv.py - adversary for 5-partition rules in the n = 4 band (agent crux).

K: diameter-1 set in R^4 (WLOG constant width 1), circumball B(0, sqrt r), contacts p_i (|p_i|^2 = r, 0 in conv).
The adversary chooses a configuration (contacts, weights, frame witnesses) and two points x, y in one part of the
rule; every listed point lies in B(0, sqrt r) and all pairwise distances except |x - y| are <= 1.  Parts are convex,
so max |x - y| >= 1 gives a diameter-1 set with a unit pair inside one part (rule fails).

Type 4 ('t4'): contacts p_1..p_4 in H = e4^perp; frame t = h_K(e4) in [1 - R, 1/2] (sign of e4 chosen so),
  witnesses a+ = (al, t), a- = (al, t - 1) (constant width: x(e4) - x(-e4) = e4); K in the slab t - 1 <= x4 <= t.
Rules (env RULE):
  cap:C        part 5 = {x4 <= C}; parts i = {x4 >= C} cap Voronoi cell of p_i in H.
  capt:D       part 5 = {x4 <= t - 1 + D} (relative to the bottom witness).
  pow:S:W      power diagram, sites p_1..p_4 (weight 0) and s5 = (0,0,0,-S) (weight W).
Usage: crux_adv.py TYPE R NSTART SEED PART [LMIN]   (PART = 1 or 5)"""
import sys, os, json, numpy as np
from scipy.optimize import minimize

typ, r, NS, seed, PART = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
LMIN = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-3
RULE = os.environ.get('RULE', 'cap:-0.36')
R = np.sqrt(r); rng = np.random.default_rng(seed)

blocks = {}; N = [0]
def add(name, size): blocks[name] = (N[0], size); N[0] += size
def g(z, name): o, s = blocks[name]; return z[o:o + s]

assert typ == 't4'
add('P', 12); add('lam', 4); add('al', 3); add('t', 1); add('x', 4); add('y', 4)
iu = np.triu_indices(4, 1)

def pts(z):
    P3 = g(z, 'P').reshape(4, 3); P = np.c_[P3, np.zeros(4)]
    al = g(z, 'al'); t = g(z, 't')[0]
    ap = np.r_[al, t]; am = np.r_[al, t - 1]
    return P, g(z, 'lam'), ap, am, t, g(z, 'x'), g(z, 'y')

def part_cons(v, P, t, k):
    """inequality constraints (>= 0) for point v to lie in part k"""
    kind, *par = RULE.split(':'); par = [float(q) for q in par]
    if kind in ('cap', 'capt'):
        C = par[0] if kind == 'cap' else t - 1 + par[0]
        if k == 5: return np.array([C - v[3]])
        i = k - 1
        return np.r_[v[3] - C, [(P[i] - P[j]) @ v for j in range(4) if j != i]]
    if kind == 'pow':
        S, W = par
        sites = np.vstack([P, [0, 0, 0, -S]]); w = np.r_[np.zeros(4), W]
        i = k - 1
        # |v - s_i|^2 - w_i <= |v - s_j|^2 - w_j  <=>  2<v, s_i - s_j> - |s_i|^2 + |s_j|^2 + w_i - w_j >= 0
        return np.array([2 * (sites[i] - sites[j]) @ v - sites[i] @ sites[i] + sites[j] @ sites[j] + w[i] - w[j] for j in range(5) if j != i])
    raise ValueError(RULE)

def eqf(z):
    P, lam, ap, am, t, x, y = pts(z)
    return np.r_[np.sum(P ** 2, 1) - r, lam @ P[:, :3], np.sum(lam) - 1]

def ineqf(z):
    P, lam, ap, am, t, x, y = pts(z)
    D = np.sum((P[:, None] - P[None]) ** 2, 2)[iu]
    out = [lam - LMIN, 1 - D, [r - ap @ ap, r - am @ am], 1 - np.sum((P - ap) ** 2, 1), 1 - np.sum((P - am) ** 2, 1),
           [t - (1 - R), 0.5 - t]]
    for v in (x, y):
        out += [[r - v @ v], 1 - np.sum((P - v) ** 2, 1), [1 - np.sum((v - ap) ** 2), 1 - np.sum((v - am) ** 2)], [t - v[3], v[3] - t + 1],
                part_cons(v, P, t, PART)]
    return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])

cons = [{'type': 'eq', 'fun': eqf}, {'type': 'ineq', 'fun': ineqf}]
T0 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)

def start():
    Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    P = T0 @ Q.T + rng.uniform(0, 0.3) * rng.normal(size=(4, 3)); P = R * P / np.linalg.norm(P, axis=1)[:, None]
    t = rng.uniform(1 - R, 0.5); amax = np.sqrt(max(r - (1 - t) ** 2, 0)); al = rng.normal(size=3); al *= amax * rng.uniform() / np.linalg.norm(al)
    def pt():
        if PART == 5: v = np.r_[0.3 * rng.normal(size=3), rng.uniform(t - 1, t - 1 + 0.4)]
        else: v = np.r_[P[0] * rng.uniform(-0.3, 1) + 0.2 * rng.normal(size=3), rng.uniform(t - 1, t)]
        return v
    return np.r_[P.ravel(), np.full(4, 0.25), al, t, pt(), pt()]

best = (-1, None)
for st in range(NS):
    z0 = start()
    res = minimize(lambda z: -np.sum((g(z, 'x') - g(z, 'y')) ** 2), z0, constraints=cons, method='SLSQP',
                   options={'maxiter': 800, 'ftol': 1e-12})
    z = res.x; viol = max(np.max(np.abs(eqf(z))), max(0, -np.min(ineqf(z))))
    val = np.sqrt(max(-res.fun, 0))
    if viol < 1e-8 and val > best[0]: best = (val, z.copy())
if best[1] is None:
    print(json.dumps({'type': typ, 'r': r, 'rule': RULE, 'part': PART, 'best': None})); sys.exit()
P, lam, ap, am, t, x, y = pts(best[1])
ed = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2))[iu]
allp = {'p%d' % (i + 1): P[i] for i in range(4)}; allp.update({'a+': ap, 'a-': am, 'x': x, 'y': y})
act = [k1 + '-' + k2 for k1 in allp for k2 in allp if k1 < k2 and abs(np.linalg.norm(allp[k1] - allp[k2]) - 1) < 1e-6]
print(json.dumps({'type': typ, 'r': r, 'rule': RULE, 'part': PART, 'best': round(float(best[0]), 6), 'lam': [round(float(v), 4) for v in lam],
                  'edges': [round(float(v), 4) for v in sorted(ed)], 't': round(float(t), 4), 'al': [round(float(v), 4) for v in ap[:3]],
                  'x': [round(float(v), 4) for v in x], 'y': [round(float(v), 4) for v in y], 'unit_pairs': act}))
os.makedirs('Borsuk/agents/crux/out', exist_ok=True)
json.dump({'type': typ, 'r': r, 'rule': RULE, 'part': PART, 'z': best[1].tolist(), 'val': float(best[0])},
          open('Borsuk/agents/crux/out/adv_%s_%s_%s_p%d_%d.json' % (typ, r, RULE.replace(':', '_'), PART, seed), 'w'))
