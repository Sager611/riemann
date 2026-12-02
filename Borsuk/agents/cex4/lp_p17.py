#!/usr/bin/env python3
"""cex4: Delsarte-Schoenberg LP test of a rank-4 vector colouring of Paley(17).
If P17 is a subgraph of the diameter graph of X in R^4 (circumcentre c, circumradius^2 r), the unit vectors v_x = (x-c)/|x-c|
in S^3 have <v_x, v_y> <= cos phi_min(r) = 1 - 1/(2r) on every edge (B6'). For unit vectors in R^4 the matrices [U_k(<v_i,v_j>)]
(Chebyshev U_k = Gegenbauer C_k^(1)) are PSD (Schoenberg). Averaging over Aut(P17) (arc- and non-arc-transitive) gives
three eigenvalue conditions per k on the edge / non-edge averages of U_k. LP over distributions mu_E on [-1, ce], mu_N on [-1, 1].
Usage: lp_p17.py ce K NT"""
import sys, numpy as np
from scipy.optimize import linprog
ce = float(sys.argv[1]); K = int(sys.argv[2]); NT = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
th1, th2 = (-1 + 17 ** 0.5) / 2, (-1 - 17 ** 0.5) / 2
tE = np.linspace(-1, ce, NT); tN = np.linspace(-1, 1, 2 * NT)
def U(k, t):
    a, b = np.ones_like(t), 2 * t
    if k == 0: return a
    for _ in range(k - 1): a, b = b, 2 * t * b - a
    return b
nE, nN = len(tE), len(tN); A_ub = []; b_ub = []
for k in range(1, K + 1):
    uE, uN = U(k, tE), U(k, tN)
    for (cE, cN) in ((8, 8), (th1, -1 - th1), (th2, -1 - th2)):
        A_ub.append(np.r_[-cE * uE, -cN * uN]); b_ub.append(k + 1)          # (k+1) + cE*E[U_k] + cN*N[U_k] >= 0
A_eq = np.array([np.r_[np.ones(nE), np.zeros(nN)], np.r_[np.zeros(nE), np.ones(nN)]]); b_eq = [1, 1]
res = linprog(np.zeros(nE + nN), A_ub=np.array(A_ub), b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method='highs')
print('ce %.5f (angle %.3f deg) K %d: %s' % (ce, np.degrees(np.arccos(ce)), K, 'FEASIBLE' if res.status == 0 else 'INFEASIBLE (status %d)' % res.status))
