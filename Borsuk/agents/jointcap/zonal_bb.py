"""zonal_bb.py (NUMERICAL): explicit bang-bang zonal constant-width bodies with n = 2k+1 zero spheres (k zeros per hemisphere
side + equator). phi(theta) on [0, pi/2]: hub cap phi = -1/2 + C cos(theta) on [0, t1] (vertex of K at C*axis), then arcs
phi'' + phi = -+1/2 alternating, zeros spaced D = 2*arctan(2g), slopes +-g, with t1 = arctan(2g) and t1 + k*D = pi/2.
Checks lam1 = phi''+phi, lam2 = phi' cot + phi in [-1/2,1/2] and evaluates 15 P(N_F) (forced and not) with psi from psi_<r>.json.
Usage: python zonal_bb.py r"""
import sys
import numpy as np
sys.argv = [sys.argv[0], sys.argv[1], "1", "0"] + sys.argv[2:]
import zonal as Z

r = sys.argv[1]


def build(k):
    # 5 zeros: arctan(2g) + k*2*arctan(2g) = pi/2  =>  (2k+1) arctan(2g) = pi/2
    a1 = np.pi / 2 / (2 * k + 1)
    g = np.tan(a1) / 2
    D = 2 * a1
    th = Z.TH
    phi = np.empty_like(th)
    dphi = np.empty_like(th)
    lam = np.empty_like(th)
    C = 1 / (2 * np.cos(a1))
    m = th <= a1
    phi[m] = -0.5 + C * np.cos(th[m])
    dphi[m] = -C * np.sin(th[m])
    lam[m] = -0.5
    # beyond a1: arcs; at zero a1 slope is -g (phi decreasing through 0 -> negative)
    for j in range(k):
        t0 = a1 + j * D
        mm = (th > t0) & (th <= t0 + D + 1e-15)
        t = th[mm] - t0
        sgn = 1.0 if j % 2 == 0 else -1.0     # first arc: phi < 0, convex: phi'' + phi = +1/2
        # y'' + y = sgn/2, y(0) = 0, y'(0) = -sgn*g
        phi[mm] = sgn * 0.5 * (1 - np.cos(t)) - sgn * g * np.sin(t)
        dphi[mm] = sgn * 0.5 * np.sin(t) - sgn * g * np.cos(t)
        lam[mm] = sgn * 0.5
    return g, phi, dphi, lam


for k in [0, 1, 2, 3, 4]:
    g, phi, dphi, lam = build(k)
    th = Z.TH
    lam2 = dphi[1:] / np.tan(th[1:]) + phi[1:]
    ell = np.sqrt(dphi ** 2 + phi ** 2)
    w = (2 / np.pi) * np.sin(th) ** 2 * Z.psi_vec(phi, ell)
    val = 15 * 2 * np.trapezoid(w, th)
    valf = 15 * 2 * np.trapezoid(w * (ell ** 2 + np.abs(phi) <= Z.RQ), th)
    print(f"r={r} zeros={2*k+1} g={g:.4f} phi(pi/2)={phi[-1]:.2e} max|lam2|={np.abs(lam2).max():.4f} max|lam1|={np.abs(lam).max():.3f}: "
          f"15 P(N_F) = {val:.4f}  forced = {valf:.4f}", flush=True)

