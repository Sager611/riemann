#!/usr/bin/env python3
"""Level-2 Lasserre relaxation, O(4)-symmetrised and facially reduced, for: circulant graph H = Cay(Z_N, ±S) realised as a
diameter subgraph in R^d with x_0 = 0.  Gram entries G_p (p = (i,j), 1 <= i <= j < N) satisfy the edge equations A G = 1;
G = g0 + B phi (phi in R^r, r = 136 - rank A for P17).  Moment matrix W = E[(1,phi)(1,phi)^T] >= 0 (W_00 = 1).
With C (rows c_p = (g0_p, B_p)), E[G_p G_q] = (C W C^T)_pq, E[G_p] = (C W e_0)_p.  Blocks (valid for every probability measure
on configurations in R^d): W >= 0; Y = [E G_ij] >= 0; Sym_d = [(E G_ik G_jl + E G_il G_jk)/2 - E G_ij G_kl / d]_{(ij),(kl)} >= 0;
Alt = [(E G_ik G_jl - E G_il G_jk)/2]_{(i<j),(k<l)} >= 0; for every non-edge f = 1 - D >= 0: E[f] >= 0, [E f G_kl] >= 0.
Minimises s >= 0 with all non-edge constraints relaxed by s (E[f] >= -s, E[f G] + s I >= 0): s* > 0 => infeasible.
Usage: p17_las2.py N S(comma) d SOLVER"""
import sys, json, time, numpy as np, cvxpy as cp
t0 = time.time()
N, S, d, SOLVER = int(sys.argv[1]), [int(s) for s in sys.argv[2].split(',')], int(sys.argv[3]), sys.argv[4]
SS = set(S) | {N - s for s in S}
adj = lambda a, b: a != b and ((b - a) % N) in SS
n = N - 1
P = [(i, j) for i in range(1, N) for j in range(i, N)]; pid = {p: k for k, p in enumerate(P)}; m = len(P)
gp = lambda i, j: pid[(min(i, j), max(i, j))]
def Dvec(i, j):
    v = np.zeros(m)
    if i == 0: v[gp(j, j)] = 1
    else: v[gp(i, i)] += 1; v[gp(j, j)] += 1; v[gp(i, j)] -= 2
    return v
E_rows = []; NE = []
for i in range(N):
    for j in range(i + 1, N):
        (E_rows if adj(i, j) else NE).append(Dvec(i, j))
A = np.array(E_rows); b = np.ones(len(E_rows))
g0 = np.linalg.lstsq(A, b, rcond=None)[0]
U, s_, Vt = np.linalg.svd(A); rk = int((s_ > 1e-9).sum()); B = Vt[rk:].T          # m x r
r = B.shape[1]
C = np.hstack([g0[:, None], B])                                                   # m x (r+1)
W = cp.Variable((r + 1, r + 1), symmetric=True); s = cp.Variable(nonneg=True)
Q = C @ W @ C.T                                                                    # E[G_p G_q]
EG = C @ W[:, 0]                                                                   # E[G_p]
cons = [W >> 0, W[0, 0] == 1]
Yidx = np.array([[gp(i, j) for j in range(1, N)] for i in range(1, N)])
Ymat = cp.reshape(EG[Yidx.ravel()], (n, n), order='C'); cons.append((Ymat + Ymat.T) / 2 >> 0)
sym = [(i, j) for i in range(1, N) for j in range(i, N)]
I1 = np.array([[gp(i, k) for (k, l) in sym] for (i, j) in sym]); J1 = np.array([[gp(j, l) for (k, l) in sym] for (i, j) in sym])
I2 = np.array([[gp(i, l) for (k, l) in sym] for (i, j) in sym]); J2 = np.array([[gp(j, k) for (k, l) in sym] for (i, j) in sym])
I3 = np.array([[gp(i, j) for (k, l) in sym] for (i, j) in sym]); J3 = np.array([[gp(k, l) for (k, l) in sym] for (i, j) in sym])
ns = len(sym)
Symv = (Q[I1.ravel(), J1.ravel()] + Q[I2.ravel(), J2.ravel()]) / 2 - Q[I3.ravel(), J3.ravel()] / d
Symm = cp.reshape(Symv, (ns, ns), order='C'); cons.append((Symm + Symm.T) / 2 >> 0)
alt = [(i, j) for i in range(1, N) for j in range(i + 1, N)]; na = len(alt)
K1 = np.array([[gp(i, k) for (k, l) in alt] for (i, j) in alt]); L1 = np.array([[gp(j, l) for (k, l) in alt] for (i, j) in alt])
K2 = np.array([[gp(i, l) for (k, l) in alt] for (i, j) in alt]); L2 = np.array([[gp(j, k) for (k, l) in alt] for (i, j) in alt])
Altv = (Q[K1.ravel(), L1.ravel()] - Q[K2.ravel(), L2.ravel()]) / 2
Altm = cp.reshape(Altv, (na, na), order='C'); cons.append((Altm + Altm.T) / 2 >> 0)
for v in NE:
    # f = 1 - v.G ; E[f] = 1 - v.EG ; E[f G_kl] = EG_kl - (v^T Q)_kl
    cons.append(1 - v @ EG >= -s)
    vq = v @ Q                                                                      # length m expression
    Lv = EG[Yidx.ravel()] - vq[Yidx.ravel()]
    Lm = cp.reshape(Lv, (n, n), order='C'); cons.append((Lm + Lm.T) / 2 + s * np.eye(n) >> 0)
prob = cp.Problem(cp.Minimize(s), cons)
print(json.dumps({'built_sec': round(time.time() - t0, 1), 'pairs': m, 'r': r, 'nonedges': len(NE)}), flush=True)
try:
    prob.solve(solver=SOLVER, verbose=False)
    print(json.dumps({'status': prob.status, 's_opt': float(s.value) if s.value is not None else None, 'sec': round(time.time() - t0, 1)}))
except Exception as ex:
    print(json.dumps({'error': str(ex)[:300]}))
