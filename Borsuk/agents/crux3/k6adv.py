#!/usr/bin/env python3
"""k6adv.py (agent crux3): pattern adversary for Lemma SQ' at crux4: try to realise a K6 = (triangle of refined pieces on the upper
side) + (triangle on the lower side) + all nine cross edges by an admissible set (contacts + 2 points per edge, all distances <= 1,
edge pairs exactly 1, every point strictly inside its piece and inside Omega), multistart SLSQP.
Usage: k6adv.py GAMMA.json WORKER NWORKERS NSTART OUT.json"""
import sys, json, itertools, time, numpy as np
from scipy.optimize import minimize
G = json.load(open(sys.argv[1])); W, NW, NST, OUT = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(100 + W)
r = 1 / 3; RHO0 = 0.05; M0 = 1e-4
S4 = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float); Q = np.c_[S4 / 3, np.zeros(4)]
Minv = np.linalg.inv(np.vstack([Q[:, :3].T, np.ones(4)]))
def mu(v): return Minv @ np.r_[v[:3], 1.0]
def omega(v): return np.r_[r - v @ v, 1 - np.sum((Q - v) ** 2, 1), 0.5 - v[3]]
def conds(name):
    if name.startswith('P'):
        k = int(name[1]); return [np.eye(4)[m] for m in range(4)] + [np.eye(4)[k] - np.eye(4)[j] for j in range(4) if j != k]
    if name.startswith('F'):
        i, j = int(name[1]), int(name[3])
        return [-np.eye(4)[i]] + [np.eye(4)[m] for m in range(4) if m != i] + [np.eye(4)[j] - np.eye(4)[l] for l in range(4) if l not in (i, j)]
    i, j, a = int(name[1]), int(name[2]), int(name[4]); b = [m for m in range(4) if m not in (i, j, a)][0]
    return [-np.eye(4)[i], -np.eye(4)[j], np.eye(4)[a], np.eye(4)[b], np.eye(4)[a] - np.eye(4)[b]]
def incl(name, h, v):
    m = mu(v); return np.r_[[c @ m - M0 for c in conds(name)], h * v[3] - M0, np.sum((Q - v) ** 2, 1) - (RHO0 + M0) ** 2]
names = G['names']; T = G['table']
def conf(a, b): return T.get(a + '|' + b, T.get(b + '|' + a, 0.0)) > 1 + 1e-6
tri = [t for t in itertools.combinations(names, 3) if conf(t[0], t[1]) and conf(t[0], t[2]) and conf(t[1], t[2])]
pairs = [(a, b) for a in tri for b in tri]
pairs = pairs[W::NW]
print('triangles per side', len(tri), 'pairs for this worker', len(pairs), flush=True)
def sample_in(name, h, n=4000):
    X = rng.normal(size=(n, 4)) * 0.35; X[:, 3] = h * np.abs(X[:, 3])
    return [x for x in X if np.min(omega(x)) > 1e-6 and np.min(incl(name, h, x)) > 0]
cache = {}
def samp(name, h):
    if (name, h) not in cache: cache[(name, h)] = sample_in(name, h)
    return cache[(name, h)]
found = []; t0 = time.time(); tried = 0
for up, lo in pairs:
    V = [(n_, 1) for n_ in up] + [(n_, -1) for n_ in lo]                 # 6 classes
    E = [(i, j) for i, j in itertools.combinations(range(6), 2)]          # 15 edges (K6)
    if any(len(samp(*V[i])) == 0 for i in range(6)): continue
    npts = 2 * len(E); owner = [None] * npts
    for e, (i, j) in enumerate(E): owner[2 * e] = i; owner[2 * e + 1] = j
    def cons_in(w):
        P = w.reshape(npts, 4); out = []
        for k in range(npts):
            out.append(omega(P[k])); out.append(incl(V[owner[k]][0], V[owner[k]][1], P[k]))
            out.append(1 - np.sum((Q - P[k]) ** 2, 1))
        D2 = np.sum((P[:, None] - P[None]) ** 2, 2); iu = np.triu_indices(npts, 1)
        out.append(1 - D2[iu])
        return np.concatenate(out)
    def cons_eq(w):
        P = w.reshape(npts, 4); return np.array([np.sum((P[2 * e] - P[2 * e + 1]) ** 2) - 1 for e in range(len(E))])
    ok = False
    for _ in range(NST):
        w0 = np.concatenate([samp(*V[owner[k]])[rng.integers(len(samp(*V[owner[k]])))] for k in range(npts)])
        res = minimize(lambda w: 0.0, w0, constraints=[{'type': 'eq', 'fun': cons_eq}, {'type': 'ineq', 'fun': cons_in}], method='SLSQP',
                       options={'maxiter': 400, 'ftol': 1e-12})
        tried += 1
        if np.max(np.abs(cons_eq(res.x))) < 1e-10 and np.min(cons_in(res.x)) >= -1e-12:
            ok = True; found.append({'up': up, 'lo': lo, 'points': res.x.reshape(npts, 4).tolist()}); break
    if ok:
        print('REALISED K6', up, lo, flush=True)
        json.dump(found, open(OUT, 'w'))
    if tried % 50 == 0: print(json.dumps({'tried': tried, 'found': len(found), 'sec': round(time.time() - t0, 1)}), flush=True)
json.dump(found, open(OUT, 'w'))
print(json.dumps({'done': True, 'tried': tried, 'found': len(found), 'sec': round(time.time() - t0, 1)}), flush=True)
