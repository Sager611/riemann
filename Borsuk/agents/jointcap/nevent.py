"""T3 (NUMERICAL quadrature): probability of Theorem L's necessary event
   N = { |phi_K(d*)| <= eps, |grad phi_K(d*)| >= g, |m* - m_K(d*)| <= rho }   (d* = Q d_sigma, m* = Q m0)
for Sigma-type sets X_c = B(c,1/2) ∩ B(0,R), |c|^2 = 1/20 + kappa*delta, uniformly over ALL constant-width completions K of X_c
(robust: phi_K = <c,.>, m_K = c on the chord band U_X = {|<c,u>| <= b}; off the band |m_K - c| <= e(d) (1/2-Lipschitz),
 |phi_K| <= |<c,d>| from the support-function envelope).  Also: Theorem L's formula with the exact-chord constants.
eps, rho from consts_<r>.json (SLSQP sups over actual balanced chords). Prints 15*P(N) (robust and with K = ball)."""
import sys
import json
import numpy as np
from jc import S0, cap_fraction


def g_of(x):
    return (1 - np.sqrt(max(0.0, 1 - x * x))) / 2 if x < 1 else 0.5


def F(rho):
    return rho + np.sin(2 * rho) / 2 - (1 / np.tan(rho)) ** 2 * (rho - np.sin(2 * rho) / 2)


def pN_sigma(r, kappa, eps, rho, g, robust=True, n=200001):
    delta = r - 0.3
    c2 = 1 / 20 + kappa * delta
    cn = np.sqrt(c2)
    b = max(0.0, r - 0.25 - c2)
    gb = np.arccos(min(1.0, b / cn))
    gam = np.linspace(0, np.pi, n)
    w = (2 / np.pi) * np.sin(gam) ** 2
    cd = cn * np.cos(gam)
    t = cn * np.sin(gam)
    exc = np.where(gam < gb, gb - gam, np.where(gam > np.pi - gb, gam - (np.pi - gb), 0.0))
    e = np.sin(exc / 2) if robust else np.zeros_like(gam)
    lay = np.abs(cd) <= eps
    if robust:
        lay &= (0.5 * (1 - np.cos(exc)) - np.abs(cd)) <= eps
    grad = (t - e) >= g
    rr = np.maximum(rho - e, 0.0) ** 2 - cd ** 2
    fr = np.array([cap_fraction(ti, ri) if (li and gi) else 0.0 for ti, ri, li, gi in zip(t, rr, lay, grad)])
    return np.trapezoid(w * fr, gam)


for rs in sys.argv[1:]:
    C = json.load(open(f"consts_{rs}.json"))
    r = C["r"]
    eps, rho_d4, rho_end, mlow = C["eps_d1"], C["rho_d4"], C["rho_end"], C["mlow"]
    g1 = np.sqrt(max(0.0, mlow ** 2 - eps ** 2))
    rho0 = np.arctan(g1 / (0.5 + eps))
    thmL = 30 * eps * g_of(rho_d4 / S0) / (g1 * F(rho0)) if g1 > 0 else float("inf")
    print(f"r={r}: eps={eps:.5f} rho_d4={rho_d4:.5f} rho_end={rho_end:.5f} g1={g1:.5f} rho_d4/s0={rho_d4/S0:.3f} "
          f"| ThmL(exact consts) = {thmL:.3f}  [2pi^2/F={2*np.pi**2/F(rho0):.1f}]")
    for kappa in [0.0, 0.25, 0.5, 0.75, 1.0]:
        a = 15 * pN_sigma(r, kappa, eps, rho_end, g1, robust=True)
        bb = 15 * pN_sigma(r, kappa, eps, rho_d4, g1, robust=False)
        print(f"   kappa={kappa:.2f}: 15 P(N) robust(rho_end)={a:.4f}   ball-completion(rho_d4)={bb:.4f}", flush=True)

