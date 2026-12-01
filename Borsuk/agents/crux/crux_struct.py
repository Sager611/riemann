#!/usr/bin/env python3
"""Structure of a sampled 5-colouring of an outer body (instance JSON as in crux_beta.py) at threshold THR:
per class: size, sampled diameter, centroid, x4 range, nearest-contact histogram (contacts = first NC centers).
Usage: crux_struct.py INSTANCE.json NRAY NSUP SEED THR NC"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/code')
from p6_survey import boundary, cegar, d2
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NRAY, NSUP, seed, thr, NC = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
r = inst['r']; Cn = np.array(inst['centers'], float); cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
rng = np.random.default_rng(seed)
S1 = boundary(r, Cn, cuts, NRAY, rng)
def feas(x): return np.r_[r - x @ x, 1 - np.sum((Cn - x) ** 2, 1), [b - n @ x for n, b in cuts]]
S2 = []
for k in range(NSUP):
    u = rng.normal(size=4); u /= np.linalg.norm(u)
    res = minimize(lambda x: -u @ x, np.zeros(4), jac=lambda x: -u, constraints=[{'type': 'ineq', 'fun': feas}], method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
    if np.min(feas(res.x)) > -1e-9: S2.append(res.x)
S = np.vstack([S1, np.array(S2)])
res = cegar(S, thr, TL=1200, rng=rng, want=True)
print(res[0], res[1])
if res[0] == 'COL':
    Z, zc = res[4], res[5]; P = Cn[:NC]
    near = np.argmin(d2(Z, P), 1)
    for j in range(5):
        m = zc == j; Y = Z[m]
        dm = np.sqrt(max(d2(Y[i:i + 400], Y).max() for i in range(0, len(Y), 400)))
        print(json.dumps({'class': j, 'n': int(m.sum()), 'diam': round(float(dm), 4), 'centroid': np.round(Y.mean(0), 3).tolist(),
                          'x4': [round(float(Y[:, 3].min()), 3), round(float(Y[:, 3].max()), 3)],
                          'nearest_contact_hist': np.bincount(near[m], minlength=NC).tolist()}))
    np.save(sys.argv[1].replace('.json', '_col%.3f.npy' % thr), np.c_[Z, zc])
