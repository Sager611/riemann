"""randconf.py (agent t4dep): random NON-LIGHT five-contact configurations in the bulk: contacts on S(0, sqrt r), pairwise distance <= 0.995,
barycentric weights >= LMIN (so no SNAP light-contact regime), r uniform in [RMIN, RMAX].  Usage: randconf.py N SEED LMIN RMIN RMAX OUTDIR [SCALE=0.35]"""
import sys, os, json
import numpy as np
N, seed, LMIN, RMIN, RMAX, OUT = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
SCALE = float(sys.argv[7]) if len(sys.argv) > 7 else 0.35          # perturbation of the regular simplex directions
rng = np.random.default_rng(seed); os.makedirs(OUT, exist_ok=True); k = 0
while k < N:
    r = rng.uniform(RMIN, RMAX); R = np.sqrt(r)
    E = np.eye(5) - 0.2; U, S, _ = np.linalg.svd(E); V = U[:, :4] * S[:4]; V /= np.linalg.norm(V, axis=1, keepdims=True)
    P = V + rng.normal(scale=SCALE, size=(5, 4)); P = R * P / np.linalg.norm(P, axis=1, keepdims=True)
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2))
    if D.max() > 0.995: continue
    lam = np.linalg.solve(np.vstack([P.T, np.ones(5)]), np.r_[np.zeros(4), 1.0])
    if lam.min() < LMIN: continue
    json.dump({'P': P.tolist(), 'r': r, 'lam': lam.tolist(), 'dmin': float(D[np.triu_indices(5, 1)].min())}, open(os.path.join(OUT, 'rc%02d.json' % k), 'w'))
    print('rc%02d r %.4f lam_min %.3f contact dist %.3f..%.3f' % (k, r, lam.min(), D[np.triu_indices(5, 1)].min(), D.max())); k += 1
