"""jc.py — common geometry for agent jointcap (cell C0 of the central regular-simplex fan in R^4).
NUMERICAL helpers only (floats); certificates live in separate scripts."""
import numpy as np
from scipy.linalg import sqrtm

G = (5 * np.eye(4) - np.ones((4, 4))) / 4
A = np.real(sqrtm(G))          # columns w_1..w_4, Gram G
AI = np.linalg.inv(A)
LAM = 1 / np.sqrt(5)
S0 = np.sqrt(1 / 20)
V0 = A @ np.ones(4)            # unit, sum of w_k
SIG = np.array([1.0, 1, -1, -1])
DSIG = LAM * A @ SIG           # rigid chord direction (unit)
M0 = S0 * V0                   # rigid midpoint
X0 = M0 + DSIG / 2             # rigid endpoints (edge midpoints at radius sqrt(3/10))
Y0 = M0 - DSIG / 2


def Mop(sig):
    """M_sigma = 1/2 A diag(sig) A^-1."""
    return 0.5 * A @ np.diag(sig) @ AI


def chord_from_st(s, t):
    x, y = A @ s, A @ t
    return x, y, x - y, (x + y) / 2


def cap_fraction(t, rho2, s0=S0):
    """P(|m - P| <= sqrt(rho2)) for m uniform on the sphere of radius s0 in R^3 and a point P at distance t from its centre."""
    if rho2 <= 0:
        return 0.0
    if t <= 0:
        return 1.0 if rho2 >= s0 * s0 else 0.0
    c = (s0 * s0 + t * t - rho2) / (2 * s0 * t)
    c = min(1.0, max(-1.0, c))
    return (1 - c) / 2

