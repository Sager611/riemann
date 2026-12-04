import sys
import numpy as np
from jc import V0, DSIG, S0
from fset import member
r = float(sys.argv[1])
for s in [0.0, 0.02, -0.02, 0.04]:
    row = []
    for ell in [0.06, 0.10, 0.14, 0.18, 0.2236, 0.26, 0.30, 0.34]:
        if ell <= abs(s):
            row.append("  -  ")
            continue
        w = s * DSIG + np.sqrt(ell ** 2 - s ** 2) * V0
        v, _ = member(w, r, starts=6)
        row.append(f"{v:.3f}")
    print(f"r={r} s={s:+.2f}: " + " ".join(row), flush=True)

