"""Refined close-point bound (two back points + separation).  For theta (t = cos theta, -1/2 < t < 0) and a minimal
pair angle phi in a 6-critical configuration: c = |t| tan(phi/2)/sin theta, T2 = tan^2 delta = (1-c^2)/c^2 (delta = R_c),
G = tan^2(gamma/2) = 1/(1+2t), v = T2 - G.  Contradiction if
  (i)  c^2 < (1+2t)/(3+2t)                    (Theorem B: farthest point good), or
  (ii) v > 1 and ((G-1)/(G+1)) ((v-1)/(v+1)) > cos psi,  cos psi = (cos phi - t^2)/(1 - t^2)
       (two back points w+, w- of the farthest point are closer than the separation psi).
phi1(theta) = sup{phi : (i) or (ii) holds for all phi' in (0, phi]}.  Usage: closept2.py THETA..."""
import sys, json, numpy as np
def holds(t, phi):
    st = np.sqrt(1 - t * t); c = abs(t) * np.tan(phi / 2) / st
    if c * c < (1 + 2 * t) / (3 + 2 * t): return True
    T2 = (1 - c * c) / (c * c); G = 1 / (1 + 2 * t); v = T2 - G
    if v <= 1: return False
    return ((G - 1) / (G + 1)) * ((v - 1) / (v + 1)) > (np.cos(phi) - t * t) / (1 - t * t)
for TH in map(float, sys.argv[1:]):
    t = np.cos(np.radians(TH)); phis = np.radians(np.arange(0.01, 90, 0.01)); phi1 = None
    for p in phis:
        if not holds(t, p): phi1 = np.degrees(p); break
    st = np.sqrt(1 - t * t); phi0 = np.degrees(2 * np.arctan(st * np.sqrt((1 + 2 * t) / (3 + 2 * t)) / abs(t)))
    print(json.dumps({'theta': TH, 'phi0': round(float(phi0), 3), 'phi1': round(float(phi1), 3) if phi1 else None}), flush=True)
