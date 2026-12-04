"""zonal.py (NUMERICAL search for a saturating admissible family): zonal constant-width bodies h = 1/2 + phi(theta), theta = angle
to a fixed axis, phi(pi - theta) = -phi(theta), C^{1,1}, with the constant-width condition |Hess phi + phi| <= 1/2, i.e.
   lam1 = phi'' + phi in [-1/2, 1/2]  (meridian),   lam2 = phi' cot(theta) + phi in [-1/2, 1/2]  (two tangential directions).
Objective: 15 * P(N_F) = 15 * int_0^pi (2/pi) sin^2(theta) psi(phi, sqrt(phi'^2 + phi^2)) dtheta  (first-order coupled event).
'forced': count only directions d whose K-chord has both ends in B(0,R) (|m_K|^2 + |phi| <= r - 1/4), so that every completion of
X = K ∩ B(0,R) has the same phi and m_K there (robust over completions).
Parametrisation: lam1 piecewise constant on M equal pieces of [0, pi/2], phi(0) = a, phi'(0) = 0 (smooth pole); penalty on
phi(pi/2) != 0 and on lam2 violations.  Usage: python zonal.py r M seed [forced]"""
import sys
import json
import numpy as np
from scipy.optimize import differential_evolution

r = sys.argv[1]
M = int(sys.argv[2])
seed = int(sys.argv[3])
FORCED = len(sys.argv) > 4 and sys.argv[4] == "forced"
RQ = float(r) - 0.25
P = json.load(open(f"psi_{r}.json"))
S = np.array(P["S"])
L = np.array(P["L"])
PSI = np.zeros((len(S), len(L)))
for i, s in enumerate(S):
    for j, l in enumerate(L):
        PSI[i, j] = P["psi"].get(f"{s}_{l}", 0.0)


def psi_vec(s, ell):
    s = np.abs(s)
    out = np.zeros_like(s)
    ok = (s <= S[-1]) & (ell >= L[0]) & (ell <= L[-1])
    si, li = s[ok], ell[ok]
    i = np.clip(np.searchsorted(S, si, side="right") - 1, 0, len(S) - 2)
    j = np.clip(np.searchsorted(L, li, side="right") - 1, 0, len(L) - 2)
    ts = (si - S[i]) / (S[i + 1] - S[i])
    tl = (li - L[j]) / (L[j + 1] - L[j])
    v = (PSI[i, j] * (1 - ts) * (1 - tl) + PSI[i + 1, j] * ts * (1 - tl) + PSI[i, j + 1] * (1 - ts) * tl
         + PSI[i + 1, j + 1] * ts * tl)
    out[ok] = np.maximum(v, 0)
    return out


NG = 4000
TH = np.linspace(0, np.pi / 2, NG + 1)


def profile(p):
    a, lam = p[0], np.asarray(p[1:])
    edges = np.linspace(0, np.pi / 2, M + 1)
    idx = np.minimum((TH / (np.pi / 2) * M).astype(int), M - 1)
    f0, v0 = np.zeros(M), np.zeros(M)
    f, v = a, 0.0
    for k in range(M):
        f0[k], v0[k] = f, v
        h = edges[k + 1] - edges[k]
        y = f - lam[k]
        f, v = lam[k] + y * np.cos(h) + v * np.sin(h), -y * np.sin(h) + v * np.cos(h)
    t = TH - edges[idx]
    y = f0[idx] - lam[idx]
    phi = lam[idx] + y * np.cos(t) + v0[idx] * np.sin(t)
    dphi = -y * np.sin(t) + v0[idx] * np.cos(t)
    return phi, dphi


def objective(p, detail=False):
    phi, dphi = profile(p)
    lam2 = dphi[1:] / np.tan(TH[1:]) + phi[1:]
    viol = np.maximum(np.abs(lam2) - 0.5, 0).max() + abs(phi[-1])
    ell = np.sqrt(dphi ** 2 + phi ** 2)
    integrand = (2 / np.pi) * np.sin(TH) ** 2 * psi_vec(phi, ell)
    if FORCED:
        integrand = integrand * (ell ** 2 + np.abs(phi) <= RQ)
    val = 15 * 2 * np.trapezoid(integrand, TH)
    if detail:
        return val, viol, phi, dphi
    return -(val - 50 * viol)


if __name__ == "__main__":
    bounds = [(-0.5, 0.5)] + [(-0.5, 0.5)] * M
    res = differential_evolution(objective, bounds, seed=seed, maxiter=400, popsize=25, tol=1e-9, polish=False)
    val, viol, phi, dphi = objective(res.x, detail=True)
    zc = np.sign(phi[1:]) != np.sign(phi[:-1])
    print(f"r={r} M={M} seed={seed} forced={FORCED}: 15 P(N_F) = {val:.4f}  violation={viol:.2e}  a={res.x[0]:.4f}  "
          f"zeros(deg)={np.round(np.degrees(TH[1:][zc]), 1)} slopes={np.round(np.abs(dphi[1:][zc]), 3)}", flush=True)
    json.dump({"r": r, "M": M, "forced": FORCED, "x": [float(v) for v in res.x], "val": float(val), "viol": float(viol)},
              open(f"zonal_{r}_{M}_{seed}{'_forced' if FORCED else ''}.json", "w"))

