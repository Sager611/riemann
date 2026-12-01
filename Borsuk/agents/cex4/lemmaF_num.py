import numpy as np
from scipy.optimize import brentq
f = lambda phi: (phi - np.sin(phi)) / (2 * np.pi) - 0.2
phi = brentq(f, 1.5, 3.0)
r = 1 / (2 * (1 - np.cos(phi)))
print('phi* = %.6f rad = %.4f deg; r* = %.6f' % (phi, np.degrees(phi), r))
for rr in (0.3, 0.32, 1/3, 0.35, 3/8, 0.384):
    ph = np.arccos(1 - 1 / (2 * rr)); p = (ph - np.sin(ph)) / (2 * np.pi)
    print('r = %.4f  phi_min = %.3f deg  cap fraction %.5f  chi_f <= %.4f' % (rr, np.degrees(ph), p, 1 / p))
print('w0 (5 parts) =', np.sqrt(1 - 0.9425 ** 2), ' w0 (4 parts) =', np.sqrt(1 - 0.98 ** 2))
