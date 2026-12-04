"""psi_check.py: robustness of psi (SLSQP false negatives): recompute psi at a few (s, ell) with many more starts and
random initialisations; compare with the 3-start values.  Usage: python psi_check.py r starts"""
import sys
import numpy as np
from jc import V0, DSIG, A
from fset import member
r, ST = float(sys.argv[1]), int(sys.argv[2])
e1 = (A[:, 0] - A[:, 1]) / np.sqrt(2.5)
e2 = (A[:, 2] - A[:, 3]) / np.sqrt(2.5)
rng = np.random.default_rng(17)
bc = np.radians(80)
dirs = []
while len(dirs) < 150:
    g = np.abs(rng.normal(size=3))
    g[0] = rng.normal()
    g /= np.linalg.norm(g)
    if g[0] >= np.cos(bc):
        dirs.append(g)
capw = (1 - np.cos(bc)) / 2
for s, ell in [(0.0, 0.12), (0.0, 0.16), (0.0, 0.2236), (0.01, 0.16), (0.02, 0.2), (0.03, 0.2236)]:
    rho = np.sqrt(ell ** 2 - s ** 2)
    h3 = hS = 0
    for g in dirs:
        n = g[0] * V0 + g[1] * e1 + g[2] * e2
        w = s * DSIG + rho * n
        v3, _ = member(w, r, starts=3)
        h3 += v3 >= 1.0
        vS, _ = member(w, r, starts=ST, rng=np.random.default_rng(int(1e6 * abs(g[0] + 3 * g[1]))))
        hS += max(v3, vS) >= 1.0
    print(f"r={r} s={s} ell={ell}: psi(3 starts)={capw*h3/150:.4f}  psi({ST} starts)={capw*hS/150:.4f}", flush=True)

