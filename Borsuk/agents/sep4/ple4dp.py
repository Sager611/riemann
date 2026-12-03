"""ple4dp.py (agent sep4): condition D' of PLE4 by dense sampling (killers chosen independently per cell; no compatibility among
killers -- so D' is STRONGER than D and sufficient).  y on the south part of the sphere, y = (sqrt(r - d^2) u, -d) in V x N, u in S^2;
dead'(y) iff for every cell a: max over z in K_a = slab ∩ cell_a ∩ Omega4 of |y - z| >= T (K_a convex and contains p_a, so a killer at
distance in [T, 1] exists).  Report the smallest depth d with a dead' point (want > 1/2).  numerical: K_a sampled (NK points incl.
the slab rim), directions u on a Fibonacci grid (NU); then local refinement of the best (d, u).
Usage: ple4dp.py T DB NK NU CONF.json ..."""
import sys, json, os
import numpy as np
T = float(sys.argv[1]); DB = float(sys.argv[2]); NK = int(sys.argv[3]); NU = int(sys.argv[4]); rng = np.random.default_rng(41)


def fib(n):
    i = np.arange(n) + 0.5; phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]


for f in sys.argv[5:]:
    J = json.load(open(f)); P = np.array(J['P'], float)[:4]; r = float(J['r'])
    # frame: V = span of contacts (first 3 coords after rotation), N = 4th
    U_, S_, Vt = np.linalg.svd(P); N = Vt[3]; B = Vt[:3]          # rows of B: orthonormal basis of V
    beta = np.sqrt(max(r - T * T / 4, 0)) + DB
    # sample the slab ∩ Omega4: points (w, s), w in V (3-dim coords), s in [-beta, beta], weighted to the boundary
    Z = []
    while sum(len(z) for z in Z) < NK:
        m = 20000
        w = rng.normal(size=(m, 3)); w /= np.linalg.norm(w, axis=1)[:, None]
        s = rng.uniform(-beta, beta, m); s[: m // 3] = beta * np.sign(rng.normal(size=m // 3))
        rad = np.sqrt(np.maximum(r - s * s, 0)) * rng.uniform(0.85, 1.0, m) ** 0.2
        X4 = (w * rad[:, None]) @ B + s[:, None] * N[None]
        ok = ((X4[:, None, :] - P[None]) ** 2).sum(2).max(1) <= 1
        Z.append(X4[ok])
    Z = np.vstack(Z)[:NK]
    cellid = np.argmax(Z @ P.T, 1)
    Ks = [Z[cellid == a] for a in range(4)]
    dirs = fib(NU)

    def dead(d, u):
        y = (np.sqrt(max(r - d * d, 0)) * u) @ B - d * N
        return min(np.sqrt(((K - y) ** 2).sum(1).max()) for K in Ks)   # min over cells of max distance

    best = None
    for d in np.arange(beta + 0.002, np.sqrt(r), 0.002):
        vals = [dead(d, u) for u in dirs]
        k = int(np.argmax(vals))
        if vals[k] >= T:
            best = (d, dirs[k], vals[k]); break
    out = {'conf': os.path.basename(f)[:-5], 'r': round(r, 4), 'T': T, 'beta': round(float(beta), 4), 'NK': len(Z), 'NU': NU}
    if best is None:
        out.update(min_dead_depth=None, Dprime=True)
    else:
        out.update(min_dead_depth=round(float(best[0]), 4), Dprime=bool(best[0] > 0.5), at_u=[round(float(t), 3) for t in best[1]])
    print(json.dumps(out), flush=True)
