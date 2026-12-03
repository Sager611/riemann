import sys, json, numpy as np
from scipy.optimize import minimize
# accurate cell diameters of Omega = B(0,R) ∩ ⋂ B(q_i,1) for the central fan: local maximisation of |x-y| from the 3 Petersen pairs of each cell
inst = json.load(open(sys.argv[1])); NROT = int(sys.argv[2]); seed = int(sys.argv[3])
r = inst['r']; R = np.sqrt(r); P = np.array(inst['centers'], float)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
rng = np.random.default_rng(seed)
def haar():
    M = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(M); return Q * np.sign(np.diag(Rr))
def cell_pairs(k):
    o = [m for m in range(5) if m != k]; return [((o[0], o[1]), (o[2], o[3])), ((o[0], o[2]), (o[1], o[3])), ((o[0], o[3]), (o[1], o[2]))]
def celldiam(V, k):
    best = 0.0
    G = np.array([V[k] - V[j] for j in range(5) if j != k])        # G z >= 0
    cons = []
    for part in (0, 4):
        cons.append({'type': 'ineq', 'fun': (lambda z, part=part: G @ z[part:part + 4]), 'jac': (lambda z, part=part: np.hstack([G, np.zeros((4, 4))]) if part == 0 else np.hstack([np.zeros((4, 4)), G]))})
        cons.append({'type': 'ineq', 'fun': (lambda z, part=part: np.r_[r - z[part:part + 4] @ z[part:part + 4], [1 - (z[part:part + 4] - q) @ (z[part:part + 4] - q) for q in P]])})
    for (a, b) in cell_pairs(k):
        ea = -(V[a[0]] + V[a[1]]); ea /= np.linalg.norm(ea); eb = -(V[b[0]] + V[b[1]]); eb /= np.linalg.norm(eb)
        for sc in (0.999, 0.9, 0.75):
            z0 = np.r_[ea * R * sc, eb * R * sc]
            res = minimize(lambda z: -((z[:4] - z[4:]) @ (z[:4] - z[4:])), z0, jac=lambda z: np.r_[-2 * (z[:4] - z[4:]), 2 * (z[:4] - z[4:])], constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
            z = res.x
            ok = all(np.all(c['fun'](z) >= -1e-9) for c in cons)
            if ok: best = max(best, float(np.sqrt((z[:4] - z[4:]) @ (z[:4] - z[4:]))))
    return best
mx = []; allsafe = 0
for n in range(NROT):
    Q = haar(); V = V5 @ Q.T
    d = [celldiam(V, k) for k in range(5)]
    mx.append(max(d)); allsafe += max(d) < 1
print(json.dumps({'inst': sys.argv[1].split('/')[-1], 'r': r, 'NROT': NROT, 'P_allsafe_1': round(allsafe / NROT, 3), 'E_bad_1': None, 'best_max_cell_diam': round(min(mx), 4), 'q10_max_cell_diam': round(float(np.quantile(mx, 0.1)), 4), 'median': round(float(np.median(mx)), 4)}))
