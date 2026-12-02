#!/usr/bin/env python3
"""crux_adv.py - adversary for 5-partition rules in the n = 4 band (agent crux).

K: diameter-1 set in R^4 (WLOG constant width 1), circumball B(0, sqrt r), contacts p_i (|p_i|^2 = r, 0 in conv).
The adversary chooses a configuration (contacts, weights, frame witnesses) and two points x, y in one part of the
rule; every listed point lies in B(0, sqrt r) and all pairwise distances except |x - y| are <= 1.  Parts are convex,
so max |x - y| >= 1 gives a diameter-1 set with a unit pair inside one part (rule fails).

Type 4 ('t4'): contacts p_1..p_4 in H = e4^perp; frame t = h_K(e4) in [1 - R, 1/2] (sign of e4 chosen so),
  witnesses a+ = (al, t), a- = (al, t - 1) (constant width: x(e4) - x(-e4) = e4); K in the slab t - 1 <= x4 <= t.
Rules (env RULE):
  reg:C        part 5 = {x4 <= C}; parts i = {x4 >= C} cap cylinder over the Voronoi cone of an aligned regular tetrahedron.
  cap:C        part 5 = {x4 <= C}; parts i = {x4 >= C} cap Voronoi cell of p_i in H.
  capt:D       part 5 = {x4 <= t - 1 + D} (relative to the bottom witness).
  fan:PHI:Z0   cones from apex (0,0,0,Z0), axes (cos PHI p_i/R, sin PHI) and -e4.
  pow:S:W      power diagram, sites p_1..p_4 (weight 0) and s5 = (0,0,0,-S) (weight W).
Usage: crux_adv.py TYPE R NSTART SEED PART [LMIN]   (PART = 1 or 5)"""
import sys, os, json, numpy as np
from scipy.optimize import minimize

typ, r, NS, seed, PART = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
LMIN = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-3
RULE = os.environ.get('RULE', 'cap:-0.36')
R = np.sqrt(r); rng = np.random.default_rng(seed); NOWIT = os.environ.get('NOWIT') == '1'

blocks = {}; N = [0]
def add(name, size): blocks[name] = (N[0], size); N[0] += size
def g(z, name): o, s = blocks[name]; return z[o:o + s]

assert typ == 't4'
add('P', 12); add('lam', 4); add('al', 3); add('t', 1); add('x', 4); add('y', 4)
KDEP = RULE.split(':')[0] in ('kcap', 'kreg')
if KDEP: add('u', 4); add('v', 4)
iu = np.triu_indices(4, 1)

def pts(z):
    P3 = g(z, 'P').reshape(4, 3); P = np.c_[P3, np.zeros(4)]
    al = g(z, 'al'); t = g(z, 't')[0]
    ap = np.r_[al, t]; am = np.r_[al, t - 1]
    return P, g(z, 'lam'), ap, am, t, g(z, 'x'), g(z, 'y')

def procrustes(Qh):
    # rotation/reflection M minimising sum |M T0_i - Qh_i|^2; returns the aligned regular directions M T0_i
    U_, S_, Vt_ = np.linalg.svd(Qh.T @ T0)
    M = U_ @ Vt_
    return T0 @ M.T

def part_cons(v, P, t, k, ap=None, am=None):
    """inequality constraints (>= 0) for point v to lie in part k"""
    kind, *par = RULE.split(':'); par = [float(q) for q in par]
    if kind in ('vor5', 'vor5p'):
        # power diagram: sites p_1..p_4 (weight 0) and the bottom witness a- (weight W); vor5p: a+ instead of a-
        W = par[0]; s5 = am if kind == 'vor5' else ap
        sites = np.vstack([P, s5]); w = np.r_[np.zeros(4), W]; i = k - 1
        return np.array([2 * (sites[i] - sites[j]) @ v - sites[i] @ sites[i] + sites[j] @ sites[j] + w[i] - w[j] for j in range(5) if j != i])
    if kind == 'tilt':
        # part 5 = {<x, a+/|a+|> <= C}; parts i = complement cap regular-tetrahedron sectors
        C = par[0]; u = ap / np.linalg.norm(ap)
        if k == 5: return np.array([C - v @ u])
        Qd = procrustes(P[:, :3] / R); i = k - 1
        return np.r_[v @ u - C, [(Qd[i] - Qd[j]) @ v[:3] for j in range(4) if j != i]]
    if kind in ('kcap', 'kreg'):
        # K-dependent cap: c(K) = level where the cap first contains a diametral pair (witnesses u, v at distance 1);
        # parts i = sector_i above max(u4, v4) (the cap part has diameter < 1 by construction)
        assert k != 5
        Qd = procrustes(P[:, :3] / R) if kind == 'kreg' else P[:, :3]
        i = k - 1
        return np.array([(Qd[i] - Qd[j]) @ v[:3] for j in range(4) if j != i])
    if kind == 'reg':
        # cap {x4 <= C}; sectors = Voronoi cones of a regular tetrahedron aligned to the contacts (orthogonal Procrustes)
        C = par[0]
        if k == 5: return np.array([C - v[3]])
        Qd = procrustes(P[:, :3] / R)
        i = k - 1
        return np.r_[v[3] - C, [(Qd[i] - Qd[j]) @ v[:3] for j in range(4) if j != i]]
    if kind in ('cap', 'capt'):
        C = par[0] if kind == 'cap' else t - 1 + par[0]
        if k == 5: return np.array([C - v[3]])
        i = k - 1
        return np.r_[v[3] - C, [(P[i] - P[j]) @ v for j in range(4) if j != i]]
    if kind == 'fan':
        phi, z0 = par
        D = np.vstack([np.c_[np.cos(phi) * P[:, :3] / R, np.full(4, np.sin(phi))], [0, 0, 0, -1.0]]); c = np.array([0, 0, 0, z0])
        k0 = k - 1
        return np.array([(D[k0] - D[j]) @ (v - c) for j in range(5) if j != k0])
    if kind == 'pow':
        S, W = par
        sites = np.vstack([P, [0, 0, 0, -S]]); w = np.r_[np.zeros(4), W]
        i = k - 1
        # |v - s_i|^2 - w_i <= |v - s_j|^2 - w_j  <=>  2<v, s_i - s_j> - |s_i|^2 + |s_j|^2 + w_i - w_j >= 0
        return np.array([2 * (sites[i] - sites[j]) @ v - sites[i] @ sites[i] + sites[j] @ sites[j] + w[i] - w[j] for j in range(5) if j != i])
    raise ValueError(RULE)

def eqf(z):
    P, lam, ap, am, t, x, y = pts(z)
    e = np.r_[np.sum(P ** 2, 1) - r, lam @ P[:, :3], np.sum(lam) - 1]
    if KDEP: e = np.r_[e, np.sum((g(z, 'u') - g(z, 'v')) ** 2) - 1]
    return e

def ineqf(z):
    P, lam, ap, am, t, x, y = pts(z)
    D = np.sum((P[:, None] - P[None]) ** 2, 2)[iu]
    out = [lam - LMIN, 1 - D, [r - ap @ ap, r - am @ am], 1 - np.sum((P - ap) ** 2, 1), 1 - np.sum((P - am) ** 2, 1),
           [t - (1 - R), 0.5 - t]]
    for v in (x, y):
        if NOWIT:   # contacts + frame bit only: x4 <= 1/2
            out += [[r - v @ v], 1 - np.sum((P - v) ** 2, 1), [0.5 - v[3]], part_cons(v, P, t, PART, ap, am)]
            continue
        out += [[r - v @ v], 1 - np.sum((P - v) ** 2, 1), [1 - np.sum((v - ap) ** 2), 1 - np.sum((v - am) ** 2)], [t - v[3], v[3] - t + 1],
                part_cons(v, P, t, PART, ap, am)]
    if KDEP:
        u, w = g(z, 'u'), g(z, 'v')
        for q in (u, w):
            out += [[r - q @ q], 1 - np.sum((P - q) ** 2, 1), [1 - np.sum((q - ap) ** 2), 1 - np.sum((q - am) ** 2)], [t - q[3], q[3] - t + 1]]
        for q in (x, y):
            out += [[1 - np.sum((q - u) ** 2), 1 - np.sum((q - w) ** 2), q[3] - u[3], q[3] - w[3]]]
    return np.concatenate([np.atleast_1d(np.asarray(o, float)) for o in out])

cons = [{'type': 'eq', 'fun': eqf}, {'type': 'ineq', 'fun': ineqf}]
T0 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)

def start():
    for _ in range(1000):
        Q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        P = T0 @ Q.T + (rng.uniform(0, 0.3) if rng.uniform() < 0.7 else 0) * rng.normal(size=(4, 3)); P = R * P / np.linalg.norm(P, axis=1)[:, None]
        if np.max(np.sum((P[:, None] - P[None]) ** 2, 2)) > 1 + 1e-9: continue
        A = np.vstack([P.T, np.ones(4)]); lam, *_ = np.linalg.lstsq(A, np.r_[0, 0, 0, 1.0], rcond=None)
        if np.any(lam < LMIN) or np.linalg.norm(A @ lam - np.r_[0, 0, 0, 1.0]) > 1e-9: continue
        t = rng.uniform(1 - R, 0.5); amax = np.sqrt(max(r - (1 - t) ** 2, 0)); al = rng.normal(size=3); al *= amax * rng.uniform() / np.linalg.norm(al)
        z = np.r_[P.ravel(), lam, al, t, np.zeros(8)]
        P4, lam_, ap, am, t_, _, _ = pts(z)
        if np.min(1 - np.sum((P4 - ap) ** 2, 1)) < 0 or np.min(1 - np.sum((P4 - am) ** 2, 1)) < 0: continue
        V = np.c_[rng.uniform(-R, R, (20000, 3)), rng.uniform(t - 1, t, 20000)]
        ok = (np.sum(V ** 2, 1) <= r) & np.all(np.sum((V[:, None] - P4[None]) ** 2, 2) <= 1, 1) & (np.sum((V - ap) ** 2, 1) <= 1) & (np.sum((V - am) ** 2, 1) <= 1)
        idx = np.flatnonzero(ok)[:3000]
        idx = idx[np.array([np.all(part_cons(V[i], P4, t, PART, ap, am) >= 0) for i in idx], bool)] if len(idx) else idx
        if len(idx) < 2: continue
        i, j = rng.choice(idx, 2, replace=False)
        if not KDEP:
            z[-8:-4] = V[i]; z[-4:] = V[j]
            return z
        z = np.r_[z, np.zeros(8)]
        o = blocks['x'][0]; z[o:o + 4] = V[i]; z[o + 4:o + 8] = V[j]
        lvl = min(V[i][3], V[j][3]) - 0.05
        d = rng.normal(size=4); d[3] = 0; d /= np.linalg.norm(d)
        c0 = np.r_[0.2 * rng.normal(size=3), lvl]
        ou = blocks['u'][0]; z[ou:ou + 4] = c0 + 0.5 * d; z[ou + 4:ou + 8] = c0 - 0.5 * d
        return z
    raise RuntimeError('no start')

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
print(json.dumps({'type': typ, 'r': r, 'rule': RULE, 'part': PART, 'nowit': NOWIT, 'best': round(float(best[0]), 6), 'lam': [round(float(v), 4) for v in lam],
                  'edges': [round(float(v), 4) for v in sorted(ed)], 't': round(float(t), 4), 'al': [round(float(v), 4) for v in ap[:3]],
                  'x': [round(float(v), 4) for v in x], 'y': [round(float(v), 4) for v in y], 'unit_pairs': act}))
OUT = os.environ.get('OUTDIR', 'Borsuk/agents/crux/out'); os.makedirs(OUT, exist_ok=True)
json.dump({'type': typ, 'r': r, 'rule': RULE, 'part': PART, 'z': best[1].tolist(), 'val': float(best[0])},
          open('%s/adv_%s_%s_%s_p%d_%d.json' % (OUT, typ, r, RULE.replace(':', '_'), PART, seed), 'w'))
