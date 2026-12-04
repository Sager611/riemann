"""T5 (NUMERICAL, exact capture test, Monte Carlo over rotations): Sigma-sphere X = B(c,1/2) ∩ B(0,R), |c|^2 = 1/20 + kappa*delta.
Capture of cell 0 via sigma (Lemma J): with c' = Q^-1 c, chords are c' ± v/2 with |v| = 1, |<c',v>| <= b = R^2 - 1/4 - |c|^2;
need z := sigma ⊙ A^-1 v in the box [0, U], U = 2 A^-1 c' (so c' ∈ C0), and |<c',v>| <= b. The feasible v-set is a convex polytope
containing 0, so a unit v exists iff max |v| >= 1 over its vertices (box ∩ slab).
P15 := 15 * P(cell 0 captures via sigma) (the quantity all 15-event union bounds bound).
Usage: python sigma_exact.py r kappa N [beta_max_deg]"""
import sys
import itertools
import numpy as np
from jc import A, AI, G, S0, V0

SIG = np.array([1.0, 1, -1, -1])
DS = np.diag(SIG)
H = DS @ G @ DS                      # |v|^2 = z^T H z
r, kappa, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
bmax = np.radians(float(sys.argv[4])) if len(sys.argv) > 4 else np.radians(40)
delta = r - 0.3
c2 = 1 / 20 + kappa * delta
cn = np.sqrt(c2)
b = r - 0.25 - c2
rng = np.random.default_rng(11)
EDGES = [(i, j) for i in range(16) for j in range(16) if i < j and bin(i ^ j).count("1") == 1]
BITS = np.array([[(i >> k) & 1 for k in range(4)] for i in range(16)], dtype=float)


def captured(cp):
    U = 2 * AI @ cp
    if np.min(U) < 0:
        return False
    a = DS @ (A.T @ cp)              # <c', v> = a·z
    verts = BITS * U                  # box vertices
    av = verts @ a
    best = 0.0
    inside = np.abs(av) <= b + 1e-15
    if np.any(inside):
        best = max(best, np.max(np.einsum("ij,jk,ik->i", verts[inside], H, verts[inside])))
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


# sample directions uniformly in the cap of angular radius bmax around v0 (importance), weight = cap measure / total
def sample_cap():
    while True:
        g = rng.normal(size=4)
        g /= np.linalg.norm(g)
        if g @ V0 >= np.cos(bmax):
            return g


# cap fraction of S^3: (1/pi)(beta - sin(beta)cos(beta)) * ... use exact: vol(cap)/vol(S^3) = (2*beta - sin(2*beta))/(2*pi)
capfrac = (2 * bmax - np.sin(2 * bmax)) / (2 * np.pi)
hits = 0
maxang = 0.0
for _ in range(N):
    d = sample_cap()
    if captured(cn * d):
        hits += 1
        maxang = max(maxang, np.degrees(np.arccos(min(1, d @ V0))))
p = capfrac * hits / N
se = capfrac * np.sqrt(hits) / N
print(f"r={r} kappa={kappa} |c|^2={c2:.6f} b={b:.6f}: hits={hits}/{N} P15={15*p:.5f} ± {15*se:.5f}  P15/delta^2={15*p/delta**2:.1f}  "
      f"max capture angle from v0 {maxang:.2f} deg (cap {np.degrees(bmax):.0f})", flush=True)

