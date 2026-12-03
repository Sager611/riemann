"""kkm_sdp.py — convex (Shor + RLT) relaxation of the KKM blocking-set problem (agent open5). PILOT, numerical SDP.
Blocking set at level T for frame V (KKM.md): points z_0..z_9 in Omega5, z_s, z_{s+5} in cell s of offsets b (b_0 = 0), |z_s - z_{s+5}| >= T,
all pairwise distances <= 1. Relaxation: moment matrix M = [[1, y'], [y, Y]] >= 0 (y = 40 point coordinates + b_1..b_4), every quadratic
constraint linearised, plus RLT products of all linear constraints (cells, coordinate box |z_ik| <= sqrt r). If the SDP is infeasible at T,
no blocking set exists at level T (the frame rule then has margin T on every admissible K of the configuration); an exact version would
round the dual. Usage: kkm_sdp.py CONF.json FRAME T1,T2,...  [rlt=1]"""
import numpy as np, sys, os, json, time, itertools
import cvxpy as cp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kkm_block import load, frame

def build(P, r, V, T, rlt=True, eps=1e-6):
    n = 44; M = cp.Variable((n + 1, n + 1), symmetric=True); y = M[0, 1:]; Y = M[1:, 1:]
    def zi(i): return slice(1 + 4 * i, 1 + 4 * i + 4)
    def quad_dist2(i, j):   # |z_i - z_j|^2 as a linear expression in M
        return cp.trace(M[zi(i), zi(i)]) + cp.trace(M[zi(j), zi(j)]) - 2 * cp.trace(M[zi(i), zi(j)])
    def sq(i): return cp.trace(M[zi(i), zi(i)])
    cons = [M >> 0, M[0, 0] == 1]
    # linear constraints as coefficient vectors over (1, y): L(y) = c0 + c . y >= 0
    lins = []
    R = np.sqrt(r)
    for i in range(10):
        s = i % 5
        for t in range(5):
            if t == s: continue
            c = np.zeros(n + 1); c[1 + 4 * i: 1 + 4 * i + 4] = V[s] - V[t]
            if s > 0: c[1 + 40 + s - 1] += 1
            if t > 0: c[1 + 40 + t - 1] -= 1
            lins.append(c)
        for k in range(4):
            for sg in (1, -1):
                c = np.zeros(n + 1); c[0] = R; c[1 + 4 * i + k] = -sg; lins.append(c)
    L = np.array(lins)
    cons.append(L @ M[:, 0] >= 0)
    if rlt:
        # products L_a(y) L_b(y) = L_a' M L_b >= 0 for all pairs: one matrix inequality diag(L M L') >= 0 elementwise
        G = L @ M @ L.T
        iu = np.triu_indices(len(L))
        cons.append(G[iu] >= 0) if False else None
        cons.append(cp.vec(G, order='F') >= 0)
    for i in range(10):
        cons.append(sq(i) <= r - eps)
        for a in range(5):
            cons.append(sq(i) - 2 * P[a] @ M[0, zi(i)] + r <= 1)
    for i in range(10):
        for j in range(i + 1, 10):
            cons.append(quad_dist2(i, j) <= 1)
    for s in range(5):
        cons.append(quad_dist2(s, s + 5) >= T * T)
    return cp.Problem(cp.Minimize(0), cons)

if __name__ == '__main__':
    P, r = load(sys.argv[1]); V = frame(P, sys.argv[2]); Ts = [float(t) for t in sys.argv[3].split(',')]
    rlt = (sys.argv[4] != '0') if len(sys.argv) > 4 else True
    for T in Ts:
        t0 = time.time(); prob = build(P, r, V, T, rlt)
        try:
            prob.solve(solver=cp.CLARABEL, max_iter=300)
            st = prob.status
        except Exception as e:
            st = 'error ' + str(e)[:80]
        print(json.dumps({'conf': sys.argv[1].split('/')[-1], 'frame': sys.argv[2], 'T': T, 'rlt': rlt, 'status': st, 'sec': round(time.time() - t0, 1)}), flush=True)
