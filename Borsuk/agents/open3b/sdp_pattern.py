r"""sdp_pattern.py - SDP (outer-body) relaxation test for an abstract patch pattern at r = 1/3: points x_i = (u_i, b_i), u_i in W (the
contact plane, Gram with the contacts PSD, rank relaxed), b_i in Pi (Gram PSD, rank relaxed); linear constraints: ball |x|^2 <= 1/3,
unit balls around the contacts, closed cells, |b_i|^2 >= BETA^2, required edges |x_i - x_j|^2 >= T^2 + t, all pairs <= 1 - t.
Maximise t: if the optimum is < 0, the pattern has no realisation even in the relaxation (hence none in any admissible set).
Usage: sdp_pattern.py BETA 'cell,cell,...' 'i-j,i-j,...'   (indices 0-based)"""
import sys
import numpy as np, cvxpy as cp
BETA = float(sys.argv[1]); cells = [int(c) for c in sys.argv[2].split(',')]; E = [tuple(int(a) for a in e.split('-')) for e in sys.argv[3].split(',')]
n = len(cells); R2 = 1 / 3; T2 = 0.998001
ang = np.radians([90, 210, 330]); Pc = np.c_[np.sqrt(R2) * np.cos(ang), np.sqrt(R2) * np.sin(ang)]
# W-Gram over [p0, p1, p2, u_1..u_n]; fixed contact block
GW = cp.Variable((3 + n, 3 + n), PSD=True); GB = cp.Variable((n, n), PSD=True); t = cp.Variable()
cons = [GW[:3, :3] == Pc @ Pc.T]
def du2(i, j): return GW[3 + i, 3 + i] + GW[3 + j, 3 + j] - 2 * GW[3 + i, 3 + j]
def dup(i, k): return GW[3 + i, 3 + i] + GW[k, k] - 2 * GW[3 + i, k]
def db2(i, j): return GB[i, i] + GB[j, j] - 2 * GB[i, j]
for i in range(n):
    cons += [GW[3 + i, 3 + i] + GB[i, i] <= R2, GB[i, i] >= BETA ** 2]
    for k in range(3): cons += [dup(i, k) + GB[i, i] <= 1]
    c = cells[i]
    for k in range(3):
        if k != c: cons += [dup(i, c) <= dup(i, k)]
for i in range(n):
    for j in range(i + 1, n):
        d = du2(i, j) + db2(i, j)
        cons += [d <= 1 - t]
        if (i, j) in E or (j, i) in E: cons += [d >= T2 + t]
prob = cp.Problem(cp.Maximize(t), cons); prob.solve(solver=cp.CLARABEL)
print(f'status {prob.status}, optimal slack t = {t.value:.6f}  ->', 'RELAXATION INFEASIBLE (pattern excluded)' if t.value is not None and t.value < -1e-6 else 'relaxation feasible (no exclusion)', flush=True)
if t.value is not None:
    evW = np.linalg.eigvalsh(GW.value); evB = np.linalg.eigvalsh(GB.value)
    print('  W-Gram eigenvalues (top 4):', np.round(evW[::-1][:4], 4), ' Pi-Gram eigenvalues (top 4):', np.round(evB[::-1][:4], 4))
