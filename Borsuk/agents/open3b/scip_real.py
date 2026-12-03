r"""scip_real.py - GLOBAL (spatial branch-and-bound, SCIP) test of true-geometry realisability of one relaxation-feasible residual
configuration: variables u_i in W (R^2), b_i in Π (R^2); constraints: |x_i|^2 <= 1/3, |x_i - p_k|^2 <= 1, |b_i|^2 >= 1/16, u_i in the
closed W-Voronoi cell of its colour, |x_i - x_j|^2 <= 1 (all pairs), |x_i - x_j|^2 >= T^2 + t (edges); Π-rotation fixed (b_0 on the
positive x3-axis); maximise t.  A dual bound t_ub < 0 = SCIP-certified (floating point, NUMERICAL) non-realisability.
Usage: scip_real.py JSON INDEX TIMELIMIT"""
import sys, json, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
from pyscipopt import Model, quicksum
import c3b
J = json.load(open(sys.argv[1])); c = J[int(sys.argv[2])]; TL = float(sys.argv[3])
P = c3b.P[:3]; Pc = P[:, :2]; T2 = 0.998001
pts = c['points']; E = set(tuple(e) for e in c['edges']); n = len(pts); cells = [p[1] for p in pts]
m = Model(); m.setParam('limits/time', TL); m.setParam('numerics/feastol', 1e-7); m.hideOutput(False)
m.setParam('display/freq', 2000)
R = 1 / np.sqrt(3)
U = [[m.addVar(lb=-0.53, ub=0.53, name=f'u{i}_{a}') for a in range(2)] for i in range(n)]
B = [[m.addVar(lb=-R, ub=R, name=f'b{i}_{a}') for a in range(2)] for i in range(n)]
t = m.addVar(lb=-0.2, ub=0.05, name='t')
m.addCons(B[0][1] == 0); m.addCons(B[0][0] >= 0.25)
for i in range(n):
    u, b = U[i], B[i]; k = cells[i]
    m.addCons(u[0] * u[0] + u[1] * u[1] + b[0] * b[0] + b[1] * b[1] <= 1 / 3)
    for q in range(3):
        m.addCons((u[0] - Pc[q][0]) ** 2 + (u[1] - Pc[q][1]) ** 2 + b[0] * b[0] + b[1] * b[1] <= 1)
    m.addCons(b[0] * b[0] + b[1] * b[1] >= 1 / 16)
    for q in range(3):
        if q != k:   # |u - p_q|^2 >= |u - p_k|^2  <=>  2 <u, p_k - p_q> >= |p_k|^2 - |p_q|^2 = 0
            m.addCons(u[0] * (Pc[k][0] - Pc[q][0]) + u[1] * (Pc[k][1] - Pc[q][1]) >= 0)
for i, j in itertools.combinations(range(n), 2):
    d = quicksum((U[i][a] - U[j][a]) * (U[i][a] - U[j][a]) + (B[i][a] - B[j][a]) * (B[i][a] - B[j][a]) for a in range(2))
    m.addCons(d <= 1)
    if (i, j) in E: m.addCons(d >= T2 + t)
m.setObjective(t, 'maximize')
m.optimize()
print('status', m.getStatus(), 'primal', m.getPrimalbound() if m.getNSols() else None, 'dual bound t <=', m.getDualbound(), 'nodes', m.getNNodes(), flush=True)
