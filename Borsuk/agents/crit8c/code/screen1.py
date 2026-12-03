#!/usr/bin/env python3
"""Screen 1 (agent crit8c): dedupe funnel survivors by (degree, spectrum), then exact-ish screens per class:
theta(G) by SDP (cvxpy/SCS; theta(G-bar) = n / theta(G) for vertex-transitive G), and RV_8 numerics
(unit a_u in R^d, <a_u,a_v> <= -1/d on edges; penalty sum max(ip + 1/d, 0)^2).
Usage: screen1.py OUT.jsonl IN1.jsonl [IN2.jsonl ...]  [--d 8] [--rvstarts 4] [--thmax 8.9]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
import cvxpy as cp

args = sys.argv[1:]
def opt(name, default, typ):
    if name in args:
        i = args.index(name); v = typ(args[i + 1]); del args[i:i + 2]; return v
    return default
d = opt('--d', 8, int); RVS = opt('--rvstarts', 4, int); THMAX = opt('--thmax', 8.9, float)
out, ins = args[0], args[1:]

def build(rec, G):
    mul = G['mul']; n = len(mul); A = np.zeros((n, n), bool)
    for u in range(n):
        for s in rec['S']: A[u, mul[u][s]] = True
    assert (A == A.T).all() and not A.diagonal().any()
    return A

def theta(A):
    n = A.shape[0]; B = cp.Variable((n, n), symmetric=True)
    iu = np.argwhere(np.triu(A, 1))
    cons = [B >> 0, cp.trace(B) == 1] + [B[i, j] == 0 for i, j in iu]
    p = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    p.solve(solver=cp.SCS, eps=1e-7, max_iters=200000)
    return p.value

def rv(A, starts, seed=1):
    n = A.shape[0]; t = 1.0 / d; rng = np.random.default_rng(seed)
    def f(z):
        Z = z.reshape(n, d); nr = np.linalg.norm(Z, axis=1); U = Z / nr[:, None]
        Gm = U @ U.T; R = np.where(A, np.maximum(Gm + t, 0.0), 0.0)
        val = 0.5 * np.sum(R * R); gU = 2 * (R @ U)
        gZ = (gU - np.sum(gU * U, 1)[:, None] * U) / nr[:, None]
        return val, gZ.ravel()
    best = np.inf
    for s in range(starts):
        r = minimize(f, rng.normal(size=n * d), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'maxcor': 30, 'ftol': 1e-20, 'gtol': 1e-14})
        best = min(best, r.fun)
        if best < 1e-14: break
    return best

t0 = time.time()
classes = {}
for fn in ins:
    G = json.load(open(fn + '.group.json'))
    for line in open(fn):
        rec = json.loads(line); A = build(rec, G)
        ev = np.round(np.linalg.eigvalsh(A.astype(float)), 5)
        key = (int(A.sum(1)[0]), tuple(ev))
        if key not in classes: classes[key] = (rec, A, 1)
        else: classes[key] = (classes[key][0], classes[key][1], classes[key][2] + 1)
print(json.dumps({'classes': len(classes), 'sec': round(time.time() - t0, 1)}), flush=True)
fo = open(out, 'w'); kept = 0
for k, (key, (rec, A, mult)) in enumerate(sorted(classes.items(), key=lambda kv: kv[0][0])):
    n = A.shape[0]
    th = theta(A); thbar = n / th
    res = dict(rec); res.update({'n': n, 'mult': mult, 'theta': th, 'theta_bar': thbar, 'lam_min': float(key[1][0])})
    if thbar < THMAX:
        res['rv'] = rv(A, RVS)
        kept += 1
    fo.write(json.dumps(res) + '\n'); fo.flush()
print(json.dumps({'done': len(classes), 'theta_ok': kept, 'sec': round(time.time() - t0, 1)}))
