"""psi_slice.py (NUMERICAL): psi_r(s, ell) for ONE ell and a fine s-grid (for the translated-ball barrier X_c = B(c,1/2) ∩ B(0,R),
|c| = ell, whose forced completion data is (phi, |m_K|) = (<c,d>, |c|)).  Also prints the forced charge
15 int_{|cos g| <= b/|c|} (2/pi) sin^2 g psi(|c| cos g, |c|) dg, b = r - 1/4 - |c|^2.  Usage: python psi_slice.py r ell npts"""
import sys
import json
import numpy as np
from jc import V0, DSIG, A
from fset import member

r, ell, npts = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
e1 = (A[:, 0] - A[:, 1]) / np.sqrt(2.5)
e2 = (A[:, 2] - A[:, 3]) / np.sqrt(2.5)
rng = np.random.default_rng(17)
bc = np.radians(85)
dirs = []
while len(dirs) < npts:
    g = np.abs(rng.normal(size=3))
    g[0] = rng.normal()
    g /= np.linalg.norm(g)
    if g[0] >= np.cos(bc):
        dirs.append(g)
capw = (1 - np.cos(bc)) / 2
b = r - 0.25 - ell * ell
SS = [k * 0.005 for k in range(int(min(b, ell) / 0.005) + 2)]
out = {"r": r, "ell": ell, "b": b, "S": SS, "psi": []}
for s in SS:
    if s >= ell:
        out["psi"].append(0.0)
        continue
    rho = np.sqrt(ell ** 2 - s ** 2)
    hits, zw = 0, None
    for g in dirs:
        n = g[0] * V0 + g[1] * e1 + g[2] * e2
        v, z = member(s * DSIG + rho * n, r, starts=3, z_init=zw)
        if v >= 1.0:
            hits += 1
            zw = z
    out["psi"].append(capw * hits / npts)
    print(f"r={r} ell={ell} s={s:.3f}: psi={capw*hits/npts:.4f}", flush=True)
gam = np.linspace(0, np.pi, 20001)
s_of = np.abs(ell * np.cos(gam))
ps = np.interp(s_of, SS, out["psi"], right=0.0)
charge = 15 * np.trapezoid((2 / np.pi) * np.sin(gam) ** 2 * ps * (s_of <= b), gam)
out["charge_forced"] = charge
print(f"FORCED CHARGE r={r} |c|={ell}: {charge:.4f}  (band b={b:.4f})", flush=True)
json.dump(out, open(f"aws/slice_{r}_{ell}.json", "w"))

