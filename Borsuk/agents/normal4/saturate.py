# saturate.py IN.npy OUT.npy ETA [MAXN] [SEED] -- greedy farthest-point completion of a finite crux set X (r = 1/3):
# repeatedly add the sampled point of Omega_X = B(0,R) cap /\_{z in X} B(z,1) farthest from X, until max distance <= ETA.
# Every added point lies in Omega_X, so diam <= 1 is kept; the result is ETA-saturated up to sampling (estimate printed).
import numpy as np, sys, json
r = 1/3; R = np.sqrt(r)
X = np.load(sys.argv[1]); eta = float(sys.argv[3]); maxn = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
rng = np.random.default_rng(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
def sample_omega(X, N):
    out = []; tot = 0; tries = 0
    while tot < N and tries < 200:
        U = rng.normal(size=(4 * N, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        Y = U * (R * rng.uniform(0, 1, size=(4 * N, 1)) ** 0.25)
        ok = np.ones(len(Y), bool)
        for k in range(0, len(X), 256):
            ok &= np.all(((Y[:, None, :] - X[None, k:k + 256]) ** 2).sum(-1) <= 1 + 1e-12, axis=1)
        out.append(Y[ok]); tot += ok.sum(); tries += 1
    return np.vstack(out)[:N]
def mind(Y, X):
    m = np.full(len(Y), np.inf)
    for k in range(0, len(X), 256): m = np.minimum(m, np.sqrt(((Y[:, None, :] - X[None, k:k + 256]) ** 2).sum(-1)).min(1))
    return m
trace = []
while len(X) < maxn:
    Y = sample_omega(X, 4000); d = mind(Y, X); i = int(np.argmax(d))
    trace.append(round(float(d[i]), 4))
    if d[i] <= eta: break
    X = np.vstack([X, Y[i][None]])
np.save(sys.argv[2], X)
D = 0.0
for k in range(0, len(X), 256): D = max(D, float(np.sqrt(((X[k:k + 256, None] - X[None]) ** 2).sum(-1)).max()))
print(json.dumps({'n': len(X), 'eta_est': trace[-1], 'diam': D, 'trace_every50': trace[::50]}))
