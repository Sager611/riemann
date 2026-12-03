#!/usr/bin/env python3
"""starfree.py (agent crux3): X-free control of STAR pairs (pairs through a contact) for the central fan.  For a configuration
(contacts q_k, R^2 = r, outer body Omega = B(0,R) ∩ ⋂_j B(q_j,1)) and a rotation Q, contact k is UNSAFE at level T if its closed cell
C contains a point z of Omega with |z - q_k| >= T (C ∩ Omega is convex and contains q_k, so this is max_{C∩Omega} |z - q_k| >= T).
Reports P_star = P_Q(some contact unsafe) (the X-free star part), Σ_k P(contact k unsafe) (union-bound star part), over NROT Haar
rotations; max via SLSQP from 14 starts per contact (cell vertices, edge midpoints, face centres).
Usage: starfree.py INST NROT SEED T1,T2"""
import sys, json, itertools, numpy as np
from scipy.optimize import minimize
inst = json.load(open(sys.argv[1])); NROT, seed = int(sys.argv[2]), int(sys.argv[3]); Ts = [float(t) for t in sys.argv[4].split(',')]
r = inst['r']; R = np.sqrt(r); P = np.array(inst['centers'], float)
cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
rng = np.random.default_rng(seed)
def haar():
    M = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(M); return Q * np.sign(np.diag(Rr))
def maxdist(V, c, q):
    G = np.array([V[c] - V[j] for j in range(5) if j != c])
    cons = [{'type': 'ineq', 'fun': lambda z: G @ z, 'jac': lambda z: G},
            {'type': 'ineq', 'fun': lambda z: np.r_[r - z @ z, [1 - (z - p) @ (z - p) for p in P], [cc - nv @ z for nv, cc in cuts]]}]
    verts = [-V[m] for m in range(5) if m != c]
    starts = verts + [(a + b) / 2 for a, b in itertools.combinations(verts, 2)] + [sum(verts[i] for i in range(4) if i != j) / 3 for j in range(4)]
    best = 0.0
    for s in starts:
        z0 = s / np.linalg.norm(s) * R * 0.98
        res = minimize(lambda z: -((z - q) @ (z - q)), z0, jac=lambda z: -2 * (z - q), constraints=cons, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
        z = res.x
        if np.all(G @ z >= -1e-9) and z @ z <= r + 1e-9 and all((z - p) @ (z - p) <= 1 + 1e-9 for p in P) and all(nv @ z <= cc + 1e-9 for nv, cc in cuts):
            best = max(best, float(np.sqrt((z - q) @ (z - q))))
    return best
uns = {T: [] for T in Ts}; md = []
for n in range(NROT):
    Q = haar(); V = V5 @ Q.T; row = []
    for q in P:
        c = int(np.argmax(V @ q)); row.append(maxdist(V, c, q))
    md.append(row)
md = np.array(md); out = {'inst': sys.argv[1].split('/')[-1], 'r': round(r, 5), 'NROT': NROT}
for T in Ts:
    U = md >= T - 1e-9; out['P_star_%s' % T] = round(float(U.any(1).mean()), 3); out['sum_F_%s' % T] = round(float(U.sum(1).mean()), 3)
print(json.dumps(out), flush=True)
