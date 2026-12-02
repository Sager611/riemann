#!/usr/bin/env python3
"""cex4: heuristic BLOCKING-CONFIGURATION finder + CEGAR for open3b's Lemma FF with central simplex fans.
Family F_1..F_M (rotations Q_m; cells argmax <x, Q_m v_i>).  A blocking configuration = points x_m, y_m in Omega_3 (m <= M),
all pairwise distances (with the contacts) <= 1, |x_m - y_m| >= T, x_m and y_m in one closed cell of F_m.  Finder: penalty
minimisation (L-BFGS-B, analytic gradient) over the 2M points for random cell choices, restarts.  CEGAR: each blocking
configuration found gets a central fan with all cells < T on it (strong search) added to the family.
Usage: block_cegar.py FAMILY.npy|none T ROUNDS RESTARTS SEED OUT"""
import sys, json, time, numpy as np
def _haar4(rng):
    """Haar-distributed 4x4 orthogonal matrix (QR of a Gaussian with the sign correction of diag(R))."""
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))

from scipy.optimize import minimize
from scipy.linalg import expm
FAM, T, ROUNDS, RS, SEED, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); T0 = time.time(); logf = open(OUT + '.jsonl', 'a')
def log(**k): k['sec'] = round(time.time() - T0, 1); logf.write(json.dumps(k) + '\n'); logf.flush()
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])   # closed-form regular simplex (machine independent)
def haar(): return _haar4(rng)
fam = list(np.load(FAM)) if FAM != 'none' else [haar() for _ in range(8)]
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
def penalty(z, M, W, Tt):
    """z = 2M points (x_1..x_M, y_1..y_M); W[m] = (5, 4, 4): rows u_k - u_j (j != k) for every cell k of fan m; the cell term
    takes the best (minimum-violation) common cell of x_m, y_m (soft choice, no 5^M enumeration)."""
    P = z.reshape(2 * M, 4); A = np.vstack([CT, P]); n = len(A)
    g = np.zeros_like(A); f = 0.0
    G = A @ A.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
    v = np.triu(np.maximum(D2 - 1, 0), 1); f += (v ** 2).sum()
    cm = 2 * (v + v.T)                       # d/dA_i of sum v_ij^2 = 2 v_ij * 2 (A_i - A_j)
    g += 2 * (cm.sum(1)[:, None] * A - cm @ A)
    b = np.maximum(nn - R2, 0); f += (b ** 2).sum(); g += 4 * b[:, None] * A
    X = P[:M]; Y = P[M:]; dxy = X - Y; s = (dxy ** 2).sum(1); w = np.maximum(Tt * Tt - s, 0); f += (w ** 2).sum()
    gX = -4 * w[:, None] * dxy; g[3:3 + M] += gX; g[3 + M:] -= gX
    for m in range(M):
        hx = W[m] @ X[m]; hy = W[m] @ Y[m]                     # (5, 4)
        cx = np.minimum(hx, 0); cy = np.minimum(hy, 0); tot = (cx ** 2).sum(1) + (cy ** 2).sum(1)
        k = int(np.argmin(tot)); f += tot[k]
        g[3 + m] += 2 * W[m][k].T @ cx[k]; g[3 + M + m] += 2 * W[m][k].T @ cy[k]
    g[:3] = 0
    return f, g[3:].ravel()
def cellrows(Q, k):
    u = V5 @ Q.T; return np.array([u[k] - u[j] for j in range(5) if j != k])
def find_block(fam, Tt, restarts):
    M = len(fam)
    for r in range(restarts):
        ks = rng.integers(0, 5, size=M); W = [np.array([cellrows(fam[m], k) for k in range(5)]) for m in range(M)]
        z0 = []
        for m in range(M):                    # start: two random points of the chosen cell, far apart, near the sphere
            u = (V5 @ fam[m].T)[ks[m]]
            for _ in range(2):
                d = u + rng.normal(scale=0.7, size=4); d /= np.linalg.norm(d); z0.append(d * R)
        z0 = np.array(z0); z0 = np.vstack([z0[0::2], z0[1::2]]).ravel()
        res = minimize(penalty, z0, args=(M, W, Tt + 0.002), jac=True, method='L-BFGS-B', options={'maxiter': 4000})
        P = res.x.reshape(2 * M, 4); A = np.vstack([CT, P])
        ok = (d2(A, A).max() <= 1 + 1e-9) and ((A * A).sum(1).max() <= R2 + 1e-9) and np.all(((P[:M] - P[M:]) ** 2).sum(1) >= Tt * Tt - 1e-9)
        cells_ok = all(any((W[m][k] @ P[m] >= -1e-9).all() and (W[m][k] @ P[M + m] >= -1e-9).all() for k in range(5)) for m in range(M))
        if ok and cells_ok: return A, r + 1
    return None, restarts
iu = np.triu_indices(4, 1)
def mat(p): A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
def worstQ(Y, D, Q):
    cl = np.argmax(Y @ (V5 @ Q.T).T, 1); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
def defend(Y, nr=4000, nnm=10):
    D = np.sqrt(d2(Y, Y)); cands = [haar() for _ in range(nr)]
    vals = np.array([worstQ(Y, D, Q) for Q in cands]); order = np.argsort(vals); best = (vals[order[0]], cands[order[0]])
    for k in order[:nnm]:
        Q0 = cands[k]; res = minimize(lambda p: worstQ(Y, D, Q0 @ mat(p)), np.zeros(6), method='Nelder-Mead',
                                      options={'maxiter': 1200, 'initial_simplex': 0.3 * np.vstack([np.zeros(6), np.eye(6)])})
        if res.fun < best[0]: best = (res.fun, Q0 @ mat(res.x))
    return best
log(start=True, family=len(fam), T=T)
for rnd in range(ROUNDS):
    A, tries = find_block(fam, T, RS)
    if A is None:
        log(rnd=rnd, family=len(fam), blocking='none found', restarts=tries); np.save(OUT + '_family.npy', np.array(fam)); break
    v, Q = defend(A)
    log(rnd=rnd, family=len(fam), blocking=len(A), tries=tries, best_central_fan=round(float(v), 5))
    np.save(OUT + '_lastblock.npy', A)
    if v >= T: log(rnd=rnd, CANDIDATE_BARRIER=True); np.save(OUT + '_barrier.npy', A); break
    fam.append(Q); np.save(OUT + '_family.npy', np.array(fam))
log(end=True, family=len(fam))
