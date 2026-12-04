"""psi_vf.py (NUMERICAL): psi_vf(s, ell) = fraction of the 2-sphere {w : <w,d_v> = s, |w| = ell} lying in F_vf(r) (fset_vf.py).
Importance cap around m_v/|m_v| (in d_v^perp), full sampling (no symmetry reduction). Usage: python psi_vf.py r npts bc_deg"""
import sys
import json
import numpy as np
from fset_vf import member_vf, DV, MV

r, npts, bc = float(sys.argv[1]), int(sys.argv[2]), np.radians(float(sys.argv[3]))
mh = MV / np.linalg.norm(MV)
# orthonormal basis of d_v^perp with first vector mh
Bm = np.linalg.qr(np.column_stack([mh, DV, np.random.default_rng(0).normal(size=(4, 2))]))[0]
b1, b2 = Bm[:, 2], Bm[:, 3]
b1 -= (b1 @ DV) * DV + (b1 @ mh) * mh
b1 /= np.linalg.norm(b1)
b2 = b2 - (b2 @ DV) * DV - (b2 @ mh) * mh - (b2 @ b1) * b1
b2 /= np.linalg.norm(b2)
rng = np.random.default_rng(19)
S_GRID = [0.0, 0.001, 0.002, 0.003, 0.005, 0.008]
L_GRID = [0.18, 0.20, 0.215, 0.23, 0.245, 0.26, 0.275, 0.29, 0.31]
capw = (1 - np.cos(bc)) / 2
dirs = []
while len(dirs) < npts:
    g = rng.normal(size=3)
    g /= np.linalg.norm(g)
    if g[0] >= np.cos(bc):
        dirs.append(g)
out = {"r": r, "npts": npts, "bc_deg": float(sys.argv[3]), "S": S_GRID, "L": L_GRID, "psi": {}, "maxang": {}}
for s in S_GRID:
    for ell in L_GRID:
        rho = np.sqrt(ell ** 2 - s ** 2)
        hits, zw, maxang = 0, None, 0.0
        for g in dirs:
            n = g[0] * mh + g[1] * b1 + g[2] * b2
            w = s * DV + rho * n
            v, z = member_vf(w, r, starts=3, z_init=zw)
            if v >= 1.0:
                hits += 1
                zw = z
                maxang = max(maxang, np.degrees(np.arccos(min(1.0, g[0]))))
        psi = capw * hits / npts
        out["psi"][f"{s}_{ell}"] = psi
        out["maxang"][f"{s}_{ell}"] = maxang
        print(f"VF r={r} s={s:.3f} ell={ell:.4f}: hits {hits}/{npts} psi={psi:.4f} maxang={maxang:.1f}", flush=True)
        with open(f"psivf_{sys.argv[1]}.json", "w") as f:
            json.dump(out, f)

