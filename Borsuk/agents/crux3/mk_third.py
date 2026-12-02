import sys, json, numpy as np
from scipy.optimize import brentq
def tet(q):
    D = np.array([[0, q[0], q[1], q[2]], [q[0], 0, q[3], q[4]], [q[1], q[3], 0, q[5]], [q[2], q[4], q[5], 0]], float)
    J = np.eye(4) - 1 / 4; G = -0.5 * J @ D @ J; w, V = np.linalg.eigh(G); X = V[:, 1:] * np.sqrt(np.maximum(w[1:], 0))
    A = 2 * (X[1:] - X[0]); b = np.sum(X[1:] ** 2, 1) - np.sum(X[0] ** 2); c = np.linalg.solve(A, b); return X - c
def rr(q): X = tet(q); return float(np.mean(np.sum(X ** 2, 1))), X
def save(name, q):
    r, X = rr(q); Aw = np.vstack([X.T, np.ones(4)]); lam = np.linalg.solve(Aw, np.r_[0, 0, 0, 1.0])
    json.dump({'r': r, 'centers': np.c_[X, np.zeros(4)].tolist(), 'cuts': [[0, 0, 0, 1, 0.5]], 'lam': lam.tolist(), 'sqedges': q}, open(name, 'w'))
    print(name, 'r %.6f' % r, 'lam', np.round(lam, 3).tolist(), 'sqedges', np.round(q, 4).tolist())
target = 1 / 3
for a in (0.08, 0.05, 0.03, 0.01):     # five defects a, one defect b (edge q3q4) with r = 1/3
    f = lambda b: rr([1 - a] * 5 + [1 - b])[0] - target
    b = brentq(f, a, 0.999); save('Borsuk/agents/crux3/out/inst4_fam1_a%s.json' % a, [1 - a] * 5 + [1 - b])
R = np.sqrt(target)
for lam4 in (0.15, 0.08, 0.04):
    h = lam4 * R / (1 - lam4); rho2 = target - h * h; a2 = 3 * rho2; b2 = rho2 + (R + h) ** 2
    save('Borsuk/agents/crux3/out/inst4_pyr_l%s.json' % lam4, [a2, a2, b2, a2, b2, b2])
