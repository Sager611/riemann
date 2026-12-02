"""Best power diagram for one five-contact configuration (agent p7cert, DR_note.md trigger T2; numerical).
Cells C_i(w) = {v : <v, p_j - p_i> <= (w_i - w_j)/2 for all j} ∩ U, U = {|v|^2 <= r, |v - p_a| <= 1}.
F(w) = max_i diam C_i(w) (pair maximisation, multi-start SLSQP with warm starts); minimise F over w (w_0 = 0) by Nelder-Mead.
Usage: powopt.py ADV.json NM_ITERS SEED      (ADV.json from t5cap_adv.py; reports F at powd:1/4 weights and at the optimum)"""
import sys, json, numpy as np
from scipy.optimize import minimize
J = json.load(open(sys.argv[1])); NIT = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
z = np.array(J['z']); P = z[:20].reshape(5, 4); r = float(np.mean(np.sum(P ** 2, 1)))
Q = np.sum((P[:, None] - P[None]) ** 2, 2); Dd = np.sum(1 - Q, 1) - 1
def cons_v(v, i, w):
    return np.r_[[r - v @ v], 1 - np.sum((P - v) ** 2, 1), [(w[i] - w[j]) / 2 - (P[j] - P[i]) @ v for j in range(5) if j != i]]
warm = {}
def sample_pts(i, w, n=4000):
    V = rng.uniform(-1, 1, (n, 4)) * np.sqrt(r)
    ok = np.array([np.all(cons_v(v, i, w) >= 0) for v in V]); return V[ok]
def support(i, w, u, v0):
    res = minimize(lambda v: -u @ v, v0, jac=lambda v: -u, method='SLSQP', constraints=[{'type': 'ineq', 'fun': lambda v: cons_v(v, i, w)}],
                   options={'maxiter': 200, 'ftol': 1e-12})
    return res.x
def diam(i, w, nstart=10):
    best = (0.0, None); starts = list(warm.get(i, []))
    c0 = 0.5 * P[i]   # interior start for support points
    for _ in range(nstart):
        u = rng.normal(size=4); u /= np.linalg.norm(u)
        starts.append(np.r_[support(i, w, u, c0), support(i, w, -u, c0)])
    cons = [{'type': 'ineq', 'fun': lambda u: np.r_[cons_v(u[:4], i, w), cons_v(u[4:], i, w)]}]
    for u0 in starts:
        res = minimize(lambda u: -np.sum((u[:4] - u[4:]) ** 2), u0, method='SLSQP', constraints=cons, options={'maxiter': 300, 'ftol': 1e-12})
        u = res.x
        if np.min(np.r_[cons_v(u[:4], i, w), cons_v(u[4:], i, w)]) > -1e-9:
            d = np.linalg.norm(u[:4] - u[4:])
            if d > best[0]: best = (d, u)
    if best[1] is not None: warm[i] = [best[1]]
    return best[0]
def F(w4):
    w = np.r_[0.0, w4]; return max(diam(i, w) for i in range(5))
w_pd = 0.25 * Dd; w_pd = w_pd - w_pd[0]
warm[J['part'] - 1] = [np.r_[z[29:33], z[33:37]]]   # the adversary's far pair
f0 = F(w_pd[1:]); print(json.dumps({'src': sys.argv[1].split('/')[-1], 'r': r, 'F_powd025': round(f0, 6)}), flush=True)
best = (f0, w_pd[1:])
for rep in range(2):
    res = minimize(F, best[1] + (0 if rep == 0 else rng.normal(scale=0.01, size=4)), method='Nelder-Mead',
                   options={'maxfev': NIT, 'xatol': 1e-5, 'fatol': 1e-6, 'initial_simplex': None})
    fv = F(res.x)
    if fv < best[0]: best = (fv, res.x)
w = np.r_[0.0, best[1]]
print(json.dumps({'src': sys.argv[1].split('/')[-1], 'r': r, 'F_powd025': round(f0, 6), 'F_best': round(best[0], 6), 'w_best': np.round(w, 5).tolist(),
                  'w_powd025': np.round(w_pd, 5).tolist(), 'per_cell': [round(diam(i, w, 8), 5) for i in range(5)]}))
