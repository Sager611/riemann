#!/usr/bin/env python3
"""beta5 bracket of an outer body Omega = B(0, sqrt r) cap_k B(c_k, 1) cap {<x, n_j> <= b_j} (instance file, JSON:
{"r": r, "centers": [[...4]...], "cuts": [[n0,n1,n2,n3,b]...]}) from ray samples + support points; CEGAR (tabu + kissat)
at each threshold (p6_survey.cegar).  Prints COL (5-colourable sample: beta5(sample) < thr) / UNSAT / NOT per threshold.
Usage: crux_beta.py INSTANCE.json NRAY NSUP SEED THR1,THR2,..."""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/code')
from p6_survey import boundary, cegar
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NRAY, NSUP, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
thrs = [float(t) for t in sys.argv[5].split(',')]
r = inst['r']; Cn = np.array(inst['centers'], float); cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
rng = np.random.default_rng(seed)
S1 = boundary(r, Cn, cuts, NRAY, rng)
def feas(x):
    return np.r_[r - x @ x, 1 - np.sum((Cn - x) ** 2, 1), [b - n @ x for n, b in cuts]]
S2 = []
for k in range(NSUP):
    u = rng.normal(size=4); u /= np.linalg.norm(u)
    res = minimize(lambda x: -u @ x, np.zeros(4), jac=lambda x: -u, constraints=[{'type': 'ineq', 'fun': feas}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    x = res.x
    if np.min(feas(x)) > -1e-9:
        # pull slightly inside to stay feasible for exactness-insensitive sampling
        S2.append(x * (1 - 1e-9))
S = np.vstack([S1] + ([np.array(S2)] if S2 else []))
print(json.dumps({'inst': sys.argv[1], 'nray': len(S1), 'nsup': len(S2), 'maxdist': round(float(np.sqrt(max(((S[i] - S) ** 2).sum(1).max() for i in range(0, len(S), 50)))), 4)}), flush=True)
for t in thrs:
    res = cegar(S, t, TL=1200, rng=rng)
    print(json.dumps({'thr': t, 'res': [str(q) for q in res]}), flush=True)
