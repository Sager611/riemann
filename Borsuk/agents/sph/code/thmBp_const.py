"""Constants for Theorem B' (notes/edgeplane.md): phi0(theta) from tan(phi0/2) = sin(theta) sqrt((1+2t)/(3+2t))/|t|,
Welch bound W(N)^2 = (N-4)/(4(N-1)); find the largest theta with max(|t|, cos phi0) < W(N), and the degree-2 LP bound."""
import numpy as np
from scipy.optimize import brentq
def phi0(th):
    t = np.cos(th); return 2 * np.arctan(np.sin(th) * np.sqrt((1 + 2 * t) / (3 + 2 * t)) / abs(t))
for N in (9, 10, 11):
    W = np.sqrt((N - 4) / (4 * (N - 1)))
    th_t = np.arccos(-W)
    th_p = brentq(lambda th: np.cos(phi0(th)) - W, np.radians(110), np.radians(119.9))
    print('N', N, 'W', W, 'theta(|t|=W)', np.degrees(th_t), 'theta(cos phi0=W)', np.degrees(th_p), '-> theta2', np.degrees(min(th_t, th_p)))
for d in (110.148, 111, 112, 113, 113.285, 114, 114.09, 114.2):
    th = np.radians(d); t = np.cos(th); b = np.cos(phi0(th))
    lp = (1 - t) * (1 - b) / (0.25 + t * b) if (t + b <= 0 and 0.25 + t * b > 0) else float('nan')
    print('theta %.3f  t %.5f  phi0 %.3f  cos phi0 %.5f  LP2 bound %.3f' % (d, t, np.degrees(phi0(th)), b, lp))
