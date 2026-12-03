import numpy as np, json
from scipy.optimize import minimize
J = json.load(open('Borsuk/agents/sep4/conf/reg_0.3333.json')); P = np.array(J['P']); r = J['r']; T = 0.99; INSIDE = r - 1e-7
rng = np.random.default_rng(1)
F = (0,)
z0 = rng.normal(size=4); z0 *= np.sqrt(r) * 0.95 / np.linalg.norm(z0)
cons = [{'type': 'ineq', 'fun': lambda z, a=a: ((z - P[a]) ** 2).sum() - T * T - 1e-9} for a in F]
cons += [{'type': 'ineq', 'fun': lambda z: 1 - 2e-9 - ((z - P) ** 2).sum(1)}, {'type': 'ineq', 'fun': lambda z: INSIDE - 1e-9 - z @ z}]
w = rng.normal(size=4)
res = minimize(lambda z: -(z @ z) + 0.05 * (w @ z), z0, method='SLSQP', constraints=cons, options={'maxiter': 300})
print(res.status, res.message, res.x, [np.min(c['fun'](res.x)) for c in cons])
