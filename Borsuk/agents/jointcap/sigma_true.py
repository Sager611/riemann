"""sigma_true.py (NUMERICAL, exact capture test): TRUE E_1 of Sigma-sets X = B(c,1/2) ∩ B(0,R), |c|^2 = 1/20 + kappa*delta,
counting ALL sign patterns (Lemma J holds for every sigma): balanced (6) and vertex-facet (8); sigma = ±1 impossible for r < 0.3125.
Cell 0 bad iff some sigma captures. E_1 = 5 P(cell 0 bad). Also reports the balanced-only and VF-only parts.
Usage: python sigma_true.py r kappa N"""
import sys
import itertools
import numpy as np
from jc import A, AI, G, V0

r, kappa, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
delta = r - 0.3
c2 = 1 / 20 + kappa * delta
cn = np.sqrt(c2)
b = max(0.0, r - 0.25 - c2)
SIGS = [np.array(s, dtype=float) for s in itertools.product([1, -1], repeat=4) if abs(sum(s)) in (0, 2)]
BITS = np.array([[(i >> k) & 1 for k in range(4)] for i in range(16)], dtype=float)
EDGES = [(i, j) for i in range(16) for j in range(16) if i < j and bin(i ^ j).count("1") == 1]
rng = np.random.default_rng(29)


def cap_sig(cp, sig):
    U = 2 * AI @ cp
    if np.min(U) < 0:
        return False
    DS = np.diag(sig)
    H = DS @ G @ DS
    a = DS @ (A.T @ cp)
    verts = BITS * U
    av = verts @ a
    best = 0.0
    ins = np.abs(av) <= b + 1e-15
    if np.any(ins):
        best = np.max(np.einsum("ij,jk,ik->i", verts[ins], H, verts[ins]))
    for (i, j) in EDGES:
        for lev in (b, -b):
            d = av[j] - av[i]
            if abs(d) < 1e-300:
                continue
            tt = (lev - av[i]) / d
            if 0 <= tt <= 1:
                z = verts[i] + tt * (verts[j] - verts[i])
                best = max(best, z @ H @ z)
    return best >= 1.0


bmax = np.radians(45)
capfrac = (2 * bmax - np.sin(2 * bmax)) / (2 * np.pi)
cnt = {"any": 0, "bal": 0, "vf": 0}
for _ in range(N):
    while True:
        g = rng.normal(size=4)
        g /= np.linalg.norm(g)
        if g @ V0 >= np.cos(bmax):
            break
    cp = cn * g
    hb = any(cap_sig(cp, s) for s in SIGS if sum(s) == 0)
    hv = any(cap_sig(cp, s) for s in SIGS if abs(sum(s)) == 2)
    cnt["bal"] += hb
    cnt["vf"] += hv
    cnt["any"] += hb or hv
for k in cnt:
    p = capfrac * cnt[k] / N
    print(f"r={r} kappa={kappa}: {k:3s}: 5P = {5*p:.5f} ± {5*capfrac*np.sqrt(cnt[k])/N:.5f}   (balanced-15-event normalisation 15P_sigma ~ same)")

