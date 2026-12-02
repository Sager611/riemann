# validate_ang.py SET.npy ANG.npy : brute-force check of xang SLSQP angles (sampled min must not undercut SLSQP)
import numpy as np, sys
import xconf_lib as xl
r = 1/3
X = np.load(sys.argv[1]); rows = np.load(sys.argv[2]); n = len(X)
rng = np.random.default_rng(7)
def samp(i, N=2500):
    A, b = xl.rows_minus(X, X[i], r); y = X[i]; c = y / np.linalg.norm(y)
    out = []; tot = 0
    while tot < N:
        U = rng.normal(size=(40 * N, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        U = U[U @ c >= np.cos(np.radians(31))]
        U = U[np.all(U @ A.T >= b - 1e-12, axis=1)]
        out.append(U); tot += len(U)
        if len(U) == 0: break
    return np.vstack(out)[:N] if tot else np.zeros((0, 4))
sel = rng.choice(len(rows), size=min(40, len(rows)), replace=False)
worst = 0.0; bad = []
for t in sel:
    i, j, a = int(rows[t, 0]), int(rows[t, 1]), rows[t, 2]
    U = samp(i); W = samp(j)
    if len(U) == 0 or len(W) == 0: continue
    m = np.degrees(np.arccos(np.clip((-(U @ W.T)).max(), -1, 1)))
    if m < a - 0.05: bad.append((i, j, round(a, 3), round(m, 3)))
    worst = max(worst, a - m)
print('checked', len(sel), 'slsqp_minus_sampled_max', round(worst, 4), 'bad', bad[:10])
