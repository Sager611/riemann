import sys
import numpy as np
from fset_vf import member_vf, DV, MV, RVF
r = float(sys.argv[1])
print("|DV|", np.linalg.norm(DV), "<MV,DV>", MV @ DV, "|MV|^2", MV @ MV, "rvf-1/4", RVF - 0.25)
mh = MV / np.linalg.norm(MV)
for s in [0.0, 0.005, 0.01, 0.015]:
    row = []
    for ell in [0.16, 0.20, 0.2236, 0.245, 0.27, 0.30, 0.33]:
        w = s * DV + np.sqrt(max(ell ** 2 - s ** 2, 0)) * mh
        v, _ = member_vf(w, r, starts=6)
        row.append(f"{v:.4f}")
    print(f"r={r} s={s:.3f}: " + " ".join(row), flush=True)

