#!/usr/bin/env python3
"""cap4_diag.py (agent crux3): cap rule cells at a four-contact configuration: diameters and maximising pairs.
Cells: CAP = Omega cap {x4 <= C}; CYL_i = Omega cap {C <= x4 <= ZT} cap H-Voronoi(q_i). Omega = B(0,R) cap_i B(q_i,1).
Usage: cap4_diag.py INST.json C NSTART [ZT=0.5]"""
import sys, json, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); C = float(sys.argv[2]); NS = int(sys.argv[3]); ZT = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5
P = np.array(inst['centers']); r = inst['r']; rng = np.random.default_rng(0)
D = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2)); deg = np.sum(np.abs(D - 1) < 1e-6, 1)
hinge = [i for i in range(4) if deg[i] == 3]; wing = [i for i in range(4) if deg[i] < 3]
order = (hinge + wing) if len(hinge) == 2 else [0, 1, 2, 3]
q1, q2, q3, q4 = P[order]
e1 = (q2 - q1) / np.linalg.norm(q2 - q1); e3 = q3 - q4; e3 -= (e3 @ e1) * e1; e3 /= np.linalg.norm(e3)
e4 = np.array([0, 0, 0, 1.0]); e2 = (q3 + q4) / 2 - (q1 + q2) / 2; e2 -= (e2 @ e1) * e1 + (e2 @ e3) * e3; e2 /= np.linalg.norm(e2)
F = np.vstack([e1, e2, e3, e4])
def cons_pt(v, cell):
    out = [r - v @ v] + list(1 - np.sum((P - v) ** 2, 1))
    if cell == 'cap': out += [C - v[3]]
    else:
        i = order[cell]; out += [v[3] - C, ZT - v[3]] + [(P[i] - P[j]) @ v for j in range(4) if j != i]
    return np.array(out)
for cell in ['cap', 0, 1, 2, 3]:
    best, bz = 0, None
    cons = [{'type': 'ineq', 'fun': lambda z, c=cell: np.r_[cons_pt(z[:4], c), cons_pt(z[4:], c)]}]
    for _ in range(NS):
        z0 = rng.normal(size=8) * 0.3
        res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 600, 'ftol': 1e-13})
        if np.min(cons[0]['fun'](res.x)) > -1e-9 and -res.fun > best: best, bz = -res.fun, res.x
    x, y = bz[:4] @ F.T, bz[4:] @ F.T
    nm = 'cap' if cell == 'cap' else 'cyl_q%d' % (cell + 1)
    act = lambda v: [k + 1 for k in range(4) if abs(np.sum((bz[:4] if v == 0 else bz[4:]) - P[order[k]]) ** 2) < 0] 
    dx = [round(float(np.linalg.norm(bz[:4] - P[order[k]])), 3) for k in range(4)]; dy = [round(float(np.linalg.norm(bz[4:] - P[order[k]])), 3) for k in range(4)]
    print(json.dumps({'cell': nm, 'diam': round(float(np.sqrt(best)), 5), 'x': np.round(x, 3).tolist(), 'y': np.round(y, 3).tolist(),
                      '|x|': round(float(np.linalg.norm(bz[:4])), 3), '|y|': round(float(np.linalg.norm(bz[4:])), 3), 'dist_x_to_q': dx, 'dist_y_to_q': dy}), flush=True)
