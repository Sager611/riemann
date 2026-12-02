#!/usr/bin/env python3
"""cex4: CONTINUUM blocking adversary for central fans (falsifier of open3b's UB(1)/CF0 row attempt).  Grows an admissible X
(contacts first, R^2 = 1/3, all pairs <= 1) to block as many rotations as possible at threshold T (default 1 - 1e-6, i.e.
(near-)exact diametral pairs).  Each step: take a GOOD rotation Q from a fresh Haar sample (no closed cell of F_Q contains a pair
of X at distance >= T); place a new point z (or a pair z, z') so that some Q-cell contains z and a partner at distance >= T while
all distances to X stay <= 1 (SLSQP from many starts on the circumsphere/shell: targets are other points of that cell or new
partners on their 120-degree spheres); among feasible placements keep the one blocking the most sampled good rotations.
Reports P(good) on a fresh sample after every step; stops when no placement blocks the chosen good rotations (stuck) or
P(good) = 0.  Usage: rot_block.py T STEPS NTRAIN NFRESH SEED OUT [INIT.npy]"""
import sys, json, time, numpy as np
def _haar4(rng):
    """Haar-distributed 4x4 orthogonal matrix (QR of a Gaussian with the sign correction of diag(R))."""
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))

from scipy.optimize import minimize
T, STEPS, NTR, NFR, SEED, OUT = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); t0 = time.time(); logf = open(OUT + '.jsonl', 'a')
def log(**k): k['sec'] = round(time.time() - t0, 1); logf.write(json.dumps(k) + '\n'); logf.flush()
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
def haar(n): return [_haar4(rng) for _ in range(n)]
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
X = np.load(sys.argv[7]) if len(sys.argv) > 7 else CT.copy()
def bad_mask(X, Qs):
    """for each rotation: True if some closed cell contains a pair at distance >= T."""
    n2 = (X * X).sum(1); D = n2[:, None] + n2[None] - 2 * X @ X.T; I, J = np.nonzero(np.triu(D >= T * T - 1e-12, 1))
    out = np.zeros(len(Qs), bool)
    if len(I) == 0: return out
    for q, Q in enumerate(Qs):
        S = X @ (V5 @ Q.T).T; inc = S >= S.max(1, keepdims=True) - 1e-12
        out[q] = (inc[I] & inc[J]).any()
    return out
train = haar(NTR); fresh = haar(NFR)
def place(X, Q, k):
    """try to put a pair (existing point x of cell k, new z) or a new pair (z, z') into cell k of Q at distance >= T, admissible."""
    U = V5 @ Q.T; W = np.array([U[k] - U[j] for j in range(5) if j != k]); best = None
    cell_pts = np.flatnonzero((X @ U.T).argmax(1) == k)
    starts = []
    for x in cell_pts[:20]:
        for _ in range(4):
            g = -X[x] / max(np.linalg.norm(X[x]), 1e-9) + rng.normal(scale=0.5, size=4); g /= np.linalg.norm(g); starts.append(('one', x, g * R))
    for _ in range(12):
        a = U[k] + rng.normal(scale=0.6, size=4); a /= np.linalg.norm(a); b = U[k] + rng.normal(scale=0.6, size=4); b /= np.linalg.norm(b)
        starts.append(('two', None, np.r_[a * R, b * R]))
    for kind, x, z0 in starts:
        if kind == 'one':
            f = lambda z: 0.0
            cons = [{'type': 'ineq', 'fun': lambda z, x=x: (z - X[x]) @ (z - X[x]) - T * T},
                    {'type': 'ineq', 'fun': lambda z: 1 - ((X - z) ** 2).sum(1)},
                    {'type': 'ineq', 'fun': lambda z: R2 - z @ z},
                    {'type': 'ineq', 'fun': lambda z: W @ z}]
            res = minimize(lambda z: -(z - X[x]) @ (z - X[x]), z0, method='SLSQP', constraints=cons, options={'maxiter': 200, 'ftol': 1e-12})
            z = res.x
            if res.success and (z - X[x]) @ (z - X[x]) >= T * T - 1e-12 and ((X - z) ** 2).sum(1).max() <= 1 + 1e-12 and z @ z <= R2 + 1e-12 and (W @ z >= -1e-12).all():
                cand = z[None]
            else: continue
        else:
            cons = [{'type': 'ineq', 'fun': lambda w: (w[:4] - w[4:]) @ (w[:4] - w[4:]) - T * T},
                    {'type': 'ineq', 'fun': lambda w: 1 - (w[:4] - w[4:]) @ (w[:4] - w[4:])},
                    {'type': 'ineq', 'fun': lambda w: np.r_[1 - ((X - w[:4]) ** 2).sum(1), 1 - ((X - w[4:]) ** 2).sum(1)]},
                    {'type': 'ineq', 'fun': lambda w: np.r_[R2 - w[:4] @ w[:4], R2 - w[4:] @ w[4:]]},
                    {'type': 'ineq', 'fun': lambda w: np.r_[W @ w[:4], W @ w[4:]]}]
            res = minimize(lambda w: -(w[:4] - w[4:]) @ (w[:4] - w[4:]), z0, method='SLSQP', constraints=cons, options={'maxiter': 300, 'ftol': 1e-12})
            w = res.x; cand = np.vstack([w[:4], w[4:]])
            ok = res.success and T * T - 1e-12 <= (w[:4] - w[4:]) @ (w[:4] - w[4:]) <= 1 + 1e-12 and d2(cand, X).max() <= 1 + 1e-12 and (cand * cand).sum(1).max() <= R2 + 1e-12 and (W @ cand.T >= -1e-12).all()
            if not ok: continue
        Y = np.vstack([X, cand]); gain = bad_mask(Y, train).sum()
        if best is None or gain > best[0]: best = (gain, Y)
    return best
step = 0; stuck = 0
while step < STEPS:
    gf = ~bad_mask(X, fresh)
    if gf.sum() == 0: log(step=step, n=len(X), P_good_fresh=0.0, BLOCKED_ALL_SAMPLED=True); break
    gt = np.flatnonzero(~bad_mask(X, train))
    if len(gt) == 0: train = haar(NTR); continue
    Q = train[rng.choice(gt)]; best = None
    for k in rng.permutation(5):
        b = place(X, Q, k)
        if b is not None and (best is None or b[0] > best[0]): best = b
    if best is None:
        stuck += 1; log(step=step, n=len(X), stuck=stuck)
        if stuck >= 25: break
        continue
    X = best[1]; step += 1; np.save(OUT + '_X.npy', X)
    if step % 5 == 0 or step < 5: log(step=step, n=len(X), P_good_fresh=round(float(gf.mean()), 4), train_blocked=int(best[0]))
log(end=True, n=len(X), P_good_fresh=round(float((~bad_mask(X, fresh)).mean()), 4))
