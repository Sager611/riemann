"""est_table.py (NUMERICAL planning only): fake psi_low table from a numerical psi grid (min of bilinear interpolation over box
corners and centre, times a factor) for cert_kstar.py's cert mode.  Usage: python est_table.py psi_<r>.json factor out.json"""
import sys
import json
from fractions import Fraction as Fr
import numpy as np
d = json.load(open(sys.argv[1]))
fac = float(sys.argv[2])
S, L = np.array(d["S"]), np.array(d["L"])
M = np.zeros((len(S), len(L)))
for key, v in d["psi"].items():
    s, l = [float(x) for x in key.split("_")]
    M[np.argmin(np.abs(S - s)), np.argmin(np.abs(L - l))] = v


def interp(s, l):
    i = np.clip(np.searchsorted(S, s) - 1, 0, len(S) - 2)
    j = np.clip(np.searchsorted(L, l) - 1, 0, len(L) - 2)
    ts = np.clip((s - S[i]) / (S[i + 1] - S[i]), 0, 1)
    tl = np.clip((l - L[j]) / (L[j + 1] - L[j]), 0, 1)
    v = (1 - ts) * (1 - tl) * M[i, j] + ts * (1 - tl) * M[i + 1, j] + (1 - ts) * tl * M[i, j + 1] + ts * tl * M[i + 1, j + 1]
    return v if s <= S[-1] else 0.0


S_EDGES = [float(Fr(k, 400)) for k in range(25)]
L_EDGES = [float(Fr(16 + j, 200)) for j in range(23)]
tab = {"r": str(Fr(d["r"]).limit_denominator(100000)), "psi_low": {}}
for k in range(24):
    for j in range(22):
        sl, sh, ll, lh = S_EDGES[k], S_EDGES[k + 1], L_EDGES[j], L_EDGES[j + 1]
        v = min(interp(a, b) for a in (sl, sh, (sl + sh) / 2) for b in (ll, lh, (ll + lh) / 2)) * fac
        tab["psi_low"][f"{sl!r},{sh!r},{ll!r},{lh!r}"] = str(Fr(v).limit_denominator(10 ** 9))
json.dump(tab, open(sys.argv[3], "w"))
print("ok", sys.argv[3])

