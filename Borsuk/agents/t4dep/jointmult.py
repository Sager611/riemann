"""jointmult.py (agent t4dep): NUMERICAL experiment -- jointly optimised dual multipliers for one direction over all vertices of a
t4pd input (min over multipliers of max_v [G+_v + G-_v - N_v]); compares with per-vertex optima.  Usage: jointmult.py INPUT.in pa v0 v1 v2 v3"""
import sys, math, numpy as np
from scipy.optimize import minimize
toks = open(sys.argv[1]).read().split(); pos = 0
def nxt():
    global pos; pos += 1; return toks[pos - 1]
def hx(t): return float.fromhex(t) if t.startswith(('0x', '-0x')) else float(t)
ZT = hx(nxt()); nxt(); nxt(); nxt(); NV = int(nxt()); SV = [[hx(nxt()) for _ in range(6)] for _ in range(NV)]
mode = nxt(); K = int(nxt()); C = []; COL = []; BB = [[None] * K for _ in range(NV)]
for k in range(K):
    C.append([hx(nxt()) for _ in range(3)])
    if mode == 'sites':
        bb = (hx(nxt()), hx(nxt()))
        for v in range(NV): BB[v][k] = bb
    COL.append(int(nxt()))
if mode == 'sitesv':
    for v in range(NV):
        for k in range(K): BB[v][k] = (hx(nxt()), hx(nxt()))
PR = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
E, EPS, F = [], [], []
for v in range(NV):
    q = np.zeros((4, 4))
    for p, (a, b) in enumerate(PR): q[a, b] = q[b, a] = 1 - SV[v][p]
    Ev = np.array([[q[0, j + 1] if j == k else (q[0, j + 1] + q[0, k + 1] - q[j + 1, k + 1]) / 2 for k in range(3)] for j in range(3)])
    eps = np.diag(Ev).copy(); E.append(Ev); EPS.append(eps); F.append(eps @ np.linalg.solve(Ev, eps))
pa = int(sys.argv[2]); v0 = np.array([float(x) for x in sys.argv[3:7]])
Ereg = np.array([[1, .5, .5], [.5, 1, .5], [.5, .5, 1]]); T3 = np.linalg.inv(np.linalg.cholesky(Ereg)).T
d0 = T3 @ v0[:3]; dz0 = v0[3]
def piece(k):
    hs = [(np.zeros(3), [-1.0] * NV, [ZT] * NV)]
    for j in range(K):
        if COL[j] == COL[k]: continue
        hs.append((np.array(C[k]) - np.array(C[j]), [BB[v][k][0] - BB[v][j][0] for v in range(NV)], [BB[v][k][1] - BB[v][j][1] for v in range(NV)]))
    return hs
H = piece(pa); nh = len(H)
def G(v, m, d, dz):
    th = m[:5]; mu = m[5:]; Th = th.sum()
    D = d + sum(mu[h] * H[h][0] for h in range(nh)); zeta = dz + sum(mu[h] * H[h][1][v] for h in range(nh))
    w = D - 2 * th[2:5]; Ev, eps = E[v], EPS[v]
    num = w @ Ev @ w - 2 * th[0] * (w @ eps) + th[0] ** 2 * F[v] + zeta ** 2
    return num / (4 * Th) + D @ eps / 2 + th[1] + th[2:5] @ (1 - eps) + sum(mu[h] * H[h][2][v] for h in range(nh))
N = [math.sqrt(d0 @ E[v] @ d0 + dz0 ** 2) for v in range(NV)]
n = 5 + nh
def per_vertex(v, sgn):
    best = 9
    for trial in range(6):
        x0 = np.abs(np.random.default_rng(trial).normal(size=n)) * 0.3
        res = minimize(lambda m: G(v, np.abs(m), sgn * d0, sgn * dz0), x0, method='Nelder-Mead', options={'maxiter': 20000, 'xatol': 1e-10, 'fatol': 1e-12})
        res = minimize(lambda m: G(v, np.abs(m), sgn * d0, sgn * dz0), res.x, method='Powell', options={'maxiter': 20000, 'xtol': 1e-10, 'ftol': 1e-13})
        best = min(best, res.fun)
    return best
hp = [per_vertex(v, 1) for v in range(NV)]; hm = [per_vertex(v, -1) for v in range(NV)]
print('per-vertex optimal bounds: slack N - (h+ + h-):', [round(N[v] - hp[v] - hm[v], 5) for v in range(NV)])
# joint: minimize max_v [G+_v(m+) + G-_v(m-) - N_v]
def obj(x):
    mp, mm = np.abs(x[:n]), np.abs(x[n:])
    return max(G(v, mp, d0, dz0) + G(v, mm, -d0, -dz0) - N[v] for v in range(NV))
best = 9
for trial in range(10):
    x0 = np.abs(np.random.default_rng(100 + trial).normal(size=2 * n)) * 0.3
    for meth in ('Nelder-Mead', 'Powell', 'Nelder-Mead'):
        res = minimize(obj, x0, method=meth, options={'maxiter': 40000})
        x0 = res.x
    best = min(best, res.fun); print('trial', trial, 'joint max (G+ + G- - N)', round(res.fun, 6), flush=True)
print('BEST joint', best)
