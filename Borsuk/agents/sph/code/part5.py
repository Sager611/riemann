"""Numerical estimate of the smallest max-diameter of a partition of S^3 into 5 parts: sample N points (Gaussian,
normalised, seed), colour by the inscribed regular simplex (Voronoi), then min-conflicts local search on the conflict
graph {angle >= D}.  Prints, for each D, whether a 5-colouring of the sample with no monochromatic pair at angle >= D
was found (numerical; a sample colouring only suggests a partition).  Usage: part5.py N SEED STEPS D1 D2 ..."""
import sys, json, numpy as np
N, seed, STEPS = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); Ds = [float(x) for x in sys.argv[4:]]
rng = np.random.default_rng(seed)
P = rng.normal(size=(N, 4)); P /= np.linalg.norm(P, axis=1, keepdims=True); P = P.astype(np.float32)
S = np.eye(5) - 0.2; U, s, Vt = np.linalg.svd(S); C = (U[:, :4] * np.sqrt(s[:4])).astype(np.float32); C /= np.linalg.norm(C, axis=1, keepdims=True)
G = P @ P.T
c0 = np.argmax(P @ C.T, axis=1)
for D in Ds:
    A = (G <= np.cos(np.radians(D))).astype(np.float32); np.fill_diagonal(A, 0)
    c = c0.copy(); onehot = np.eye(5, dtype=np.float32)[c]; M = A @ onehot  # M[i,k] = conflicts of i if coloured k
    conf = M[np.arange(N), c]; best = int(conf.sum() // 2); tabu = np.zeros((N, 5), dtype=np.int64)
    for it in range(STEPS):
        bad = np.flatnonzero(conf > 0)
        if len(bad) == 0: break
        i = int(rng.choice(bad)); row = M[i].copy(); row[c[i]] = 1e9
        row[tabu[i] > it] += 1e6
        k = int(np.argmin(row + 1e-3 * rng.random(5)))
        old = c[i]; c[i] = k; tabu[i, old] = it + 10
        M[:, old] -= A[i]; M[:, k] += A[i]; conf = M[np.arange(N), c]
        tot = int(conf.sum() // 2)
        if tot < best: best = tot
    print(json.dumps({'N': N, 'D': D, 'conflicts_final': int(conf.sum() // 2), 'best': best, 'steps': it + 1, 'simplex_conflicts': int((A * (c0[:, None] == c0[None, :])).sum() // 2)}), flush=True)
    if conf.sum() == 0: np.save('Borsuk/agents/sph/out/part5_N%d_D%g.npy' % (N, D), c)
