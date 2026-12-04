"""psi.py (NUMERICAL): psi(s, ell) = fraction of the 2-sphere {w : <w,d> = s, |w| = ell} lying in F(r) (fset.py), i.e. the
conditional probability, given d* with phi_K(d*) = s and |m_K(d*)| = ell, of Theorem L's EXACT first-order (coupled) necessary event.
Symmetries used: e1 -> -e1, e2 -> -e2 (quadrant sampling), s -> -s.  Importance: directions n in the cap of angle bc around v0.
Usage: python psi.py r npts bc_deg   -> psi_<r>.json"""
import sys
import json
import numpy as np
from jc import V0, DSIG, A
from fset import member

r, npts, bc = float(sys.argv[1]), int(sys.argv[2]), np.radians(float(sys.argv[3]))
e1 = (A[:, 0] - A[:, 1]) / np.sqrt(2.5)
e2 = (A[:, 2] - A[:, 3]) / np.sqrt(2.5)
rng = np.random.default_rng(17)
S_GRID = [0.0, 0.005, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05, 0.06]
L_GRID = [0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.2, 0.2236, 0.25, 0.28, 0.31, 0.34]
capw = (1 - np.cos(bc)) / 2          # fraction of S^2 in the cap
dirs = []
while len(dirs) < npts:
    g = np.abs(rng.normal(size=3))
    g[0] = rng.normal()
    g /= np.linalg.norm(g)
    if g[0] >= np.cos(bc):
        dirs.append(g)
out = {"r": r, "npts": npts, "bc_deg": float(sys.argv[3]), "S": S_GRID, "L": L_GRID, "psi": {}, "maxang": {}}
for s in S_GRID:
    for ell in L_GRID:
        if ell <= s:
            continue
        rho = np.sqrt(ell ** 2 - s ** 2)
        hits, zw, maxang = 0, None, 0.0
        for g in dirs:
            n = g[0] * V0 + g[1] * e1 + g[2] * e2
            w = s * DSIG + rho * n
            v, z = member(w, r, starts=3, z_init=zw)
            if v >= 1.0:
                hits += 1
                zw = z
                maxang = max(maxang, np.degrees(np.arccos(min(1.0, g[0]))))
        psi = capw * hits / npts
        out["psi"][f"{s}_{ell}"] = psi
        out["maxang"][f"{s}_{ell}"] = maxang
        print(f"r={r} s={s:.3f} ell={ell:.4f}: hits {hits}/{npts} psi={psi:.4f} maxang={maxang:.1f}", flush=True)
        with open(f"psi_{sys.argv[1]}.json", "w") as f:
            json.dump(out, f)

