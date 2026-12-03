"""t4fam.py (agent t4dep): NUMERICAL best literal T4-family rule (cap {z <= C} + 4 contact cylinders argmax_i <x, p_i>/R + w_i)
at one configuration: max part diameter (cpd.evaluate, cap as a steep power-diagram site) minimised over C (grid + golden section),
then over power shifts w (Nelder-Mead from w = 0).  Usage: t4fam.py q01,..,q23 [LAM]"""
import sys, os, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4dlib import tet, omega_parts, starts
from cpd import evaluate
q = [float(v) for v in sys.argv[1].split(',')]; LAM = float(sys.argv[2]) if len(sys.argv) > 2 else 400.0
X, r, lam = tet(q); cen, r2, A0, b0 = omega_parts(X, r); R = np.sqrt(r); U = starts(48, 7)


def rule(C, w):
    th = np.zeros((5, 5)); th[0] = [0, 0, 0, -LAM, LAM * C]
    for i in range(4): th[1 + i, :3] = X[i] / R; th[1 + i, 4] = w[i]
    return th


def val(C, w):
    v, cm, _ = evaluate(rule(C, w), list(range(5)), cen, r2, A0, b0, U); return v, cm


Cs = np.linspace(-0.45, 0.2, 27); vs = [val(C, np.zeros(4))[0] for C in Cs]; i = int(np.argmin(vs))
a, b = Cs[max(i - 1, 0)], Cs[min(i + 1, len(Cs) - 1)]; g = (np.sqrt(5) - 1) / 2
for _ in range(30):
    c1, c2 = b - g * (b - a), a + g * (b - a)
    if val(c1, np.zeros(4))[0] < val(c2, np.zeros(4))[0]: b = c2
    else: a = c1
C0 = 0.5 * (a + b); v0, cm0 = val(C0, np.zeros(4))
print('r %.6f symmetric: C %.5f value %.5f parts %s' % (r, C0, v0, np.round(cm0, 5).tolist()), flush=True)
res = minimize(lambda z: val(z[0], np.r_[0.0, z[1:]])[0], np.r_[C0, 0, 0, 0], method='Nelder-Mead',
               options={'xatol': 1e-5, 'fatol': 1e-6, 'maxiter': 400, 'initial_simplex': np.vstack([np.r_[C0, 0, 0, 0]] + [np.r_[C0, 0, 0, 0] + 0.02 * np.eye(4)[k] for k in range(4)])})
v1, cm1 = val(res.x[0], np.r_[0.0, res.x[1:]])
print('with power shifts: C %.5f w %s value %.5f parts %s' % (res.x[0], np.round(res.x[1:], 5).tolist(), v1, np.round(cm1, 5).tolist()), flush=True)
