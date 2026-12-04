"""bound_joint.py (NUMERICAL estimate; orchestrator review 2026-12-04_1212): ONE coupled first-order inequality for the balanced
AND vertex-facet families on the same completion K:
   E_1(X) <= (1/2pi^2) int_{S^3} Psi_r(phi_K(d), |m_K(d)|) dd,   Psi_r = 15 psi_bal + 20 psi_vf      (Theorem L*, both families)
bounded over all K by one layer-cake LP with ONE tube/area budget per level (shared by both families), versus the separate sum.
Also: the joint charge on adversaries (Sigma-sets, the E_1 = 0 body K_*), counting only forced directions.
Usage: python bound_joint.py r"""
import sys
import json
import numpy as np
from scipy.optimize import linprog

r = sys.argv[1]
rr = float(r)


def load(fn):
    P = json.load(open(fn))
    S, L = np.array(P["S"]), np.array(P["L"])
    T = np.zeros((len(S), len(L)))
    for i, s in enumerate(S):
        for j, l in enumerate(L):
            T[i, j] = P["psi"].get(f"{s}_{l}", 0.0)
    return S, L, T


def interp(S, L, T):
    def f(s, ell):
        s = np.abs(np.asarray(s, dtype=float))
        ell = np.asarray(ell, dtype=float)
        out = np.zeros(np.broadcast(s, ell).shape)
        s, ell = np.broadcast_arrays(s, ell)
        ok = (s <= S[-1]) & (ell >= L[0]) & (ell <= L[-1])
        si, li = s[ok], ell[ok]
        i = np.clip(np.searchsorted(S, si, side="right") - 1, 0, len(S) - 2)
        j = np.clip(np.searchsorted(L, li, side="right") - 1, 0, len(L) - 2)
        ts = (si - S[i]) / (S[i + 1] - S[i])
        tl = (li - L[j]) / (L[j + 1] - L[j])
        v = T[i, j] * (1 - ts) * (1 - tl) + T[i + 1, j] * ts * (1 - tl) + T[i, j + 1] * (1 - ts) * tl + T[i + 1, j + 1] * ts * tl
        out[ok] = np.maximum(v, 0)
        return out
    return f


pb = interp(*load(f"psi_{r}.json"))
try:
    pv = interp(*load(f"psivf_{r}.json"))
except FileNotFoundError:
    pv = lambda s, ell: np.zeros(np.broadcast(np.asarray(s), np.asarray(ell)).shape)   # r <= 0.3101: no VF chords (C0)


def F(rho):
    return rho + np.sin(2 * rho) / 2 - (1 / np.tan(rho)) ** 2 * (rho - np.sin(2 * rho) / 2)


gg = np.linspace(0.01, 0.40, 140)


def lp(s, Wfun):
    W = np.array([Wfun(s, np.sqrt(g * g + s * s)) / g for g in gg])
    if W.max() <= 0:
        return 0.0
    n = len(gg)
    res = linprog(-W, A_ub=np.triu(np.ones((n, n))), b_ub=np.array([2 * np.pi ** 2 / F(np.arctan(g / (0.5 + abs(s)))) for g in gg]),
                  bounds=[(0, None)] * n, method="highs")
    return -res.fun


ss = np.linspace(-0.045, 0.045, 91)
fb = lambda s, l: 15 * float(pb(s, l))
fv = lambda s, l: 20 * float(pv(s, l))
fj = lambda s, l: fb(s, l) + fv(s, l)
Bb = np.trapezoid([lp(s, fb) for s in ss], ss) / (2 * np.pi ** 2)
Bv = np.trapezoid([lp(s, fv) for s in ss], ss) / (2 * np.pi ** 2)
Bj = np.trapezoid([lp(s, fj) for s in ss], ss) / (2 * np.pi ** 2)
print(f"r={rr}: separate B_bal = {Bb:.4f}, B_vf = {Bv:.4f}, sum = {Bb+Bv:.4f};  JOINT (one area budget) = {Bj:.4f}")
gam = np.linspace(0, np.pi, 40001)
w = (2 / np.pi) * np.sin(gam) ** 2
RQ = rr - 0.25
for cn in [0.15, 0.18, 0.2, 0.2236, np.sqrt(0.05 + 0.5 * (rr - 0.3)), np.sqrt(0.05 + (rr - 0.3))]:
    s, ell = cn * np.cos(gam), np.full_like(gam, cn)
    forced = (ell ** 2 + np.abs(s)) <= RQ + 1e-15
    cb = np.trapezoid(w * 15 * pb(s, ell), gam)
    cv = np.trapezoid(w * 20 * pv(s, ell), gam)
    cbf = np.trapezoid(w * 15 * pb(s, ell) * forced, gam)
    cvf = np.trapezoid(w * 20 * pv(s, ell) * forced, gam)
    print(f"  Sigma |c|={cn:.4f}: ball-completion bal {cb:.4f} + vf {cv:.4f} = {cb+cv:.4f};  forced-only {cbf+cvf:.4f}")

