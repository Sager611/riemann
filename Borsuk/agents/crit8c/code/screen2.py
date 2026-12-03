#!/usr/bin/env python3
"""Screen 2 (agent crit8c): spectral dedupe, then RV_d numerics first (cheap filter), theta(G-bar) SDP only for RV passers.
Usage: screen2.py OUT.jsonl IN.jsonl [--d 8] [--rvstarts 3] [--rvtol 1e-9] [--maxclasses N] [--mindeg k] [--maxdeg k]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
args = sys.argv[1:]
def opt(name, default, typ):
    if name in args:
        i = args.index(name); v = typ(args[i + 1]); del args[i:i + 2]; return v
    return default
d = opt('--d', 8, int); RVS = opt('--rvstarts', 3, int); RVTOL = opt('--rvtol', 1e-9, float)
MAXC = opt('--maxclasses', 10 ** 9, int); MIND = opt('--mindeg', 0, int); MAXD = opt('--maxdeg', 999, int)
out, fn = args[0], args[1]
G = json.load(open(fn + '.group.json')); mul = G['mul']; n = len(mul)
def build(S):
    A = np.zeros((n, n), bool)
    for u in range(n):
        for s in S: A[u, mul[u][s]] = True
    return A
def rv(A, starts, seed=1):
    t = 1.0 / d; rng = np.random.default_rng(seed); E = np.argwhere(np.triu(A, 1))
    def f(z):
        Z = z.reshape(n, d); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]
        ip = np.einsum('ij,ij->i', U[E[:, 0]], U[E[:, 1]]); r = np.maximum(ip + t, 0.0)
        val = np.sum(r * r)
        gU = np.zeros_like(U); w = 2 * r
        np.add.at(gU, E[:, 0], w[:, None] * U[E[:, 1]]); np.add.at(gU, E[:, 1], w[:, None] * U[E[:, 0]])
        gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
        return val, gZ.ravel()
    best = np.inf; bz = None
    for s in range(starts):
        r = minimize(f, rng.normal(size=n * d), jac=True, method='L-BFGS-B', options={'maxiter': 30000, 'maxcor': 30, 'ftol': 1e-22, 'gtol': 1e-15})
        if r.fun < best: best, bz = r.fun, r.x
        if best < RVTOL: break
    return best
t0 = time.time(); classes = {}
for line in open(fn):
    rec = json.loads(line)
    if not (MIND <= rec['deg'] <= MAXD): continue
    A = build(rec['S']); ev = np.round(np.linalg.eigvalsh(A.astype(float)), 4)
    key = (rec['deg'], tuple(ev))
    if key in classes: classes[key][1] += 1
    else: classes[key] = [rec, 1]
print(json.dumps({'classes': len(classes), 'sec': round(time.time() - t0, 1)}), flush=True)
fo = open(out, 'w'); npass = 0
for k, (key, (rec, mult)) in enumerate(sorted(classes.items(), key=lambda kv: kv[0][0])):
    if k >= MAXC: break
    A = build(rec['S']); res = {'group': rec['group'], 'S': rec['S'], 'deg': rec['deg'], 'mult': mult, 'lam_min': float(key[1][0])}
    res['rv'] = rv(A, RVS)
    if res['rv'] < RVTOL:
        npass += 1
        import cvxpy as cp
        B = cp.Variable((n, n), symmetric=True); iu = np.argwhere(np.triu(A, 1))
        p = cp.Problem(cp.Maximize(cp.sum(B)), [B >> 0, cp.trace(B) == 1] + [B[i, j] == 0 for i, j in iu])
        p.solve(solver=cp.SCS, eps=1e-7, max_iters=200000); res['theta'] = p.value; res['theta_bar'] = n / p.value
    fo.write(json.dumps(res) + '\n'); fo.flush()
print(json.dumps({'tested': min(len(classes), MAXC), 'rv_pass': npass, 'sec': round(time.time() - t0, 1)}))
