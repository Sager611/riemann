"""bound_star.py (NUMERICAL estimate of a would-be rigorous bound): best bound obtainable from the EXACT coupled first-order
necessary event (psi grid from psi.py), coarea, and the two-sided-ball tube capacity (LAYER.md Lemma T), via a layer-cake LP
over the gradient distribution on each level set:
   E_bal <= 15/(2 pi^2) * int ds  max { int W_s(g) dmu(g) : mu([g,inf)) <= T(g,s) for all g },  W_s(g) = psi(s, sqrt(g^2+s^2))/g,
   T(g,s) = 2 pi^2 / F(rho0), tan rho0 = g/(1/2+|s|).
Also: 15 P(N) on Sigma-spheres |c| (completion = ball; and 'forced' part only), for comparison with true E (sigma_exact.py).
Usage: python bound_star.py r"""
import sys
import json
import numpy as np
from scipy.optimize import linprog

r = sys.argv[1]
P = json.load(open(f"psi_{r}.json"))
S = np.array(P["S"])
L = np.array(P["L"])
PSI = np.zeros((len(S), len(L)))
for i, s in enumerate(S):
    for j, l in enumerate(L):
        PSI[i, j] = P["psi"].get(f"{s}_{l}", 0.0)


def psi(s, ell):
    s = abs(s)
    if s > S[-1] or ell < L[0] or ell > L[-1]:
        return 0.0
    i = min(np.searchsorted(S, s, side="right") - 1, len(S) - 2)
    j = min(np.searchsorted(L, ell, side="right") - 1, len(L) - 2)
    ts = (s - S[i]) / (S[i + 1] - S[i])
    tl = (ell - L[j]) / (L[j + 1] - L[j])
    v = (PSI[i, j] * (1 - ts) * (1 - tl) + PSI[i + 1, j] * ts * (1 - tl) + PSI[i, j + 1] * (1 - ts) * tl
         + PSI[i + 1, j + 1] * ts * tl)
    return max(0.0, v)


def F(rho):
    return rho + np.sin(2 * rho) / 2 - (1 / np.tan(rho)) ** 2 * (rho - np.sin(2 * rho) / 2)


def T(g, s):
    rho0 = np.arctan(g / (0.5 + abs(s)))
    return 2 * np.pi ** 2 / F(rho0)


gg = np.linspace(0.01, 0.40, 160)


def lp(s):
    W = np.array([psi(s, np.sqrt(g * g + s * s)) / g for g in gg])
    if W.max() <= 0:
        return 0.0
    n = len(gg)
    A_ub = np.triu(np.ones((n, n)))     # row i: sum_{j>=i} m_j <= T_i
    b_ub = np.array([T(g, s) for g in gg])
    res = linprog(-W, A_ub=A_ub, b_ub=b_ub, bounds=[(0, None)] * n, method="highs")
    return -res.fun


ss = np.linspace(-S[-1], S[-1], 81)
vals = np.array([lp(s) for s in ss])
B = 15 / (2 * np.pi ** 2) * np.trapezoid(vals, ss)
rr = float(r)
print(f"r={rr}: coupled-first-order + tube bound B = {B:.4f}   (psi max {PSI.max():.4f}; s-support where psi>0: "
      f"{max([S[i] for i in range(len(S)) if PSI[i].max() > 0], default=0):.3f})")
gam = np.linspace(0, np.pi, 20001)
for cn in [0.12, 0.15, 0.18, 0.2, 0.2236, np.sqrt(0.05 + 0.5 * (rr - 0.3)), np.sqrt(0.05 + (rr - 0.3))]:
    b = max(0.0, rr - 0.25 - cn * cn)
    w = (2 / np.pi) * np.sin(gam) ** 2
    ps = np.array([psi(cn * np.cos(x), cn) for x in gam])
    naive = 15 * np.trapezoid(w * ps, gam)
    forced = 15 * np.trapezoid(w * ps * (np.abs(cn * np.cos(gam)) <= b), gam)
    print(f"   Sigma |c|={cn:.4f} (|c|^2={cn*cn:.4f}, band b={b:.4f}): 15 P(N_F) ball-completion={naive:.4f}  forced-only={forced:.4f}")

