# Adversarial spherical crux sets: T ⊂ S^3, angular diameter <= 120 deg (inner products >= -1/2), containing the great-circle
# triangle.  Objective: fraction of a fixed set of random rotations of the regular simplex partition (apex 0) for which some
# cell contains a pair of T with inner product <= -1/2 + tol (angle >= ~119.7 deg).  Greedy + local search.
import os as _paths_os
import numpy as np, json, sys
sys.path.insert(0, 'Borsuk/code')
rng = np.random.default_rng(int(sys.argv[1])); tol = float(sys.argv[2]); NR = 1500
E0 = np.eye(5) - 0.2; E0 = E0 @ np.linalg.svd(E0)[2][:4].T; E0 /= np.linalg.norm(E0, axis=1, keepdims=True)
def rand_rot4():
    Q, Rr = np.linalg.qr(rng.normal(size=(4, 4))); Q = Q @ np.diag(np.sign(np.diag(Rr)))
    if np.linalg.det(Q) < 0: Q[:, 0] = -Q[:, 0]
    return Q
ROT = [E0 @ rand_rot4().T for _ in range(NR)]
Ph = np.array([[1, 0, 0, 0], [-0.5, np.sqrt(3) / 2, 0, 0], [-0.5, -np.sqrt(3) / 2, 0, 0]])
def fail_frac(T):
    G = T @ T.T; I, J = np.nonzero(np.triu(G <= -0.5 + tol, 1))
    if len(I) == 0: return 0.0, 0
    bad = 0
    for E in ROT:
        lab = np.argmax(T @ E.T, 1); bad += bool(np.any(lab[I] == lab[J]))
    return bad / NR, len(I)
C = rng.normal(size=(60000, 4)); C /= np.linalg.norm(C, axis=1, keepdims=True); C = C[np.all(C @ Ph.T >= -0.5, 1)]
best = (0, None)
for trial in range(int(sys.argv[3])):
    T = [p for p in Ph]; Ta = np.array(T)
    # biased greedy: prefer candidates at ~120 deg from many current points
    order = rng.permutation(len(C))
    for k in order[:20000]:
        c = C[k]
        if np.all(Ta @ c >= -0.5):
            T.append(c); Ta = np.array(T)
    f, npairs = fail_frac(Ta)
    # local search: try replacing random points by candidates that create more near-120 pairs
    for it in range(60):
        cand = C[rng.integers(len(C))]
        conflict = Ta @ cand < -0.5
        if conflict.sum() > 3 or np.any(conflict[:3]): continue
        T2 = Ta[~conflict]; T2 = np.vstack([T2, cand])
        f2, np2 = fail_frac(T2)
        if f2 >= f: Ta, f, npairs = T2, f2, np2
    print(json.dumps({'trial': trial, 'points': len(Ta), 'near120_pairs': int(npairs), 'fail_fraction': round(f, 4)}), flush=True)
    if f > best[0]: best = (f, Ta); np.save((_paths_os.environ.get('RIEMANN_PATH_BBE86EA5B7', 'input-bbe86ea5b7-%s')) % sys.argv[1], Ta)
print(json.dumps({'best_fail_fraction': round(best[0], 4)}))
