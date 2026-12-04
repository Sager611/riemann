"""cmp_h.py: compare psi (lens only) and psi_H (lens + Hermite) on a few (s, ell) at given r, same sample directions."""
import sys
import numpy as np
from jc import V0, DSIG, A
from fset import member
from fset_h import member_h
r = float(sys.argv[1])
e1 = (A[:, 0] - A[:, 1]) / np.sqrt(2.5)
e2 = (A[:, 2] - A[:, 3]) / np.sqrt(2.5)
rng = np.random.default_rng(17)
bc = np.radians(80)
dirs = []
while len(dirs) < int(sys.argv[2]):
    g = np.abs(rng.normal(size=3))
    g[0] = rng.normal()
    g /= np.linalg.norm(g)
    if g[0] >= np.cos(bc):
        dirs.append(g)
capw = (1 - np.cos(bc)) / 2
for s, ell in [(0.0, 0.16), (0.0, 0.2236), (0.01, 0.2), (0.02, 0.2236), (0.0, 0.3)]:
    rho = np.sqrt(ell ** 2 - s ** 2)
    h1 = h2 = 0
    for g in dirs:
        n = g[0] * V0 + g[1] * e1 + g[2] * e2
        w = s * DSIG + rho * n
        v1, _ = member(w, r, starts=3)
        if v1 >= 1.0:
            h1 += 1
            v2, _ = member_h(w, r, starts=3)
            h2 += v2 >= 1.0
    print(f"r={r} s={s} ell={ell}: psi={capw*h1/len(dirs):.4f}  psi_H={capw*h2/len(dirs):.4f}  ratio={h2/max(h1,1):.3f}", flush=True)

