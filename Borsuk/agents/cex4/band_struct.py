import json, sys, numpy as np
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); X = np.array([[float(Fr(v)) for v in p] for p in J['points']])
R = 3 ** -0.5; P = np.array([[R, 0, 0, 0], [-R / 2, 0.5, 0, 0], [-R / 2, -0.5, 0, 0]])
rad2 = (X * X).sum(1); dP = np.sqrt(((X[:, None] - P[None]) ** 2).sum(-1))
print('points', len(X))
print('on circumsphere (|x|^2 > 1/3 - 1e-6):', int((rad2 > 1/3 - 1e-6).sum()))
print('on S(p_k,1):', [int((np.abs(dP[:, k] - 1) < 1e-6).sum()) for k in range(3)])
print('on frame x3 = +-1/2:', int((np.abs(np.abs(X[:, 2]) - 0.5) < 1e-6).sum()), ' x4 = 1/2:', int((np.abs(X[:, 3] - 0.5) < 1e-6).sum()))
interior = (rad2 < 1/3 - 1e-6) & (np.abs(dP - 1) > 1e-6).all(1) & (np.abs(np.abs(X[:, 2]) - 0.5) > 1e-6) & (np.abs(X[:, 3] - 0.5) > 1e-6)
print('strictly interior (no active constraint at 1e-6):', int(interior.sum()))
A = np.vstack([P[:, :2].T, np.ones(3)]); mu = np.linalg.solve(A, np.vstack([X[:, :2].T, np.ones(len(X))])).T
nb = np.linalg.norm(X[:, 2:], axis=1)
print('|b| quantiles', np.round(np.quantile(nb, [0, .25, .5, .75, 1]), 3).tolist())
print('min mu quantiles', np.round(np.quantile(mu.min(1), [0, .25, .5, .75, 1]), 3).tolist(), '(min mu < 0: outside the contact triangle)')
