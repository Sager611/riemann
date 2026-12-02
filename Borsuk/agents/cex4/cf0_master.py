#!/usr/bin/env python3
"""cex4: CEGAR adversary for open3b's Lemma CF0 (CENTRAL simplex fans: cells argmax <x, Q v_i>, Q in O(4), apex 0).
Master (SAT): choose an ADMISSIBLE subset X of a pool P (contacts forced; no pair > 1) that contains, for every rotation Q in a
finite sample, a pair in one Q-cell at distance >= T.  Slave: strong central-fan search on X (random Haar rotations + Nelder-Mead,
both components of O(4)); a fan with all cells <= T is added to the sample (with a few jittered copies).  Ends when the master is
UNSAT (no admissible subset of P blocks the sampled fans: CF0 survives on P) or the slave finds no good fan (candidate barrier).
Pool: crux band set (cex4 sets/band095_S.npy, rotated to the 90/210/330 convention), cex4 T* sets, random points of Omega_3.
Usage: cf0_master.py T NRAND_POOL ROUNDS SEED OUT [NSAMPLE0]"""
import sys, json, time, numpy as np
def _haar4(rng):
    """Haar-distributed 4x4 orthogonal matrix (QR of a Gaussian with the sign correction of diag(R))."""
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))

from pysat.solvers import Cadical153
from scipy.optimize import minimize
from scipy.linalg import expm
T, NPOOL, ROUNDS, SEED, OUT = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); T0 = time.time(); logf = open(OUT + '.jsonl', 'a')
def log(**k): k['sec'] = round(time.time() - T0, 1); logf.write(json.dumps(k) + '\n'); logf.flush()
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])   # closed-form regular simplex (machine independent)
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
# pool
B = np.load('Borsuk/agents/cex4/sets/band095_S.npy'); Rz = np.array([[0, -1], [1, 0]]); B = B.copy(); B[:, :2] = B[:, :2] @ Rz.T
assert np.allclose(B[:3], CT, atol=1e-9)
parts = [CT, B[3:]] + [np.load('Borsuk/agents/cex4/sets/%s.npy' % s)[3:] for s in ('tstar15', 'tstar_s10', 'tstar_r333')]
Z = rng.normal(size=(NPOOL * 4, 4)); Z /= np.linalg.norm(Z, axis=1, keepdims=True)
Z *= (R * np.where(rng.uniform(size=len(Z)) < 0.6, 1.0, rng.uniform(0.7, 1, len(Z)) ** 0.25))[:, None]
Z = Z[(d2(Z, CT) <= 1 + 1e-12).all(1)][:NPOOL]
P = np.vstack(parts + [Z]); n = len(P)
P = P[((P * P).sum(1) <= R2 + 1e-12) & (d2(P, CT) <= 1 + 1e-12).all(1) | (np.arange(n) < 3)]; n = len(P)
DP = np.sqrt(d2(P, P)); over = np.argwhere(np.triu(DP > 1 + 1e-12, 1))
far = np.argwhere(np.triu(DP >= T, 1) & np.triu(DP <= 1 + 1e-12, 1))
log(pool=n, far_pairs=len(far), over_pairs=len(over))
def haar():
    M = _haar4(rng); return M
iu = np.triu_indices(4, 1)
def mat(p): A = np.zeros((4, 4)); A[iu] = p[:6]; A = A - A.T; return expm(A)
REF = np.diag([1.0, 1, 1, -1])
def cellsQ(Y, Q): return np.argmax(Y @ (V5 @ Q.T).T, 1)
def worstQ(Y, D, Q):
    cl = cellsQ(Y, Q); w = 0.0
    for k in range(5):
        I = np.flatnonzero(cl == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    return w
def defend(Y, nr=6000, nnm=12):
    D = np.sqrt(d2(Y, Y)); best = (9, None)
    for comp in (np.eye(4), REF):
        cands = [haar() for _ in range(nr // 2)]
        cands = [Q if np.linalg.det(Q) * np.linalg.det(comp) > 0 else Q @ REF for Q in cands]
        vals = np.array([worstQ(Y, D, Q) for Q in cands]); order = np.argsort(vals)
        for k in order[:nnm]:
            Q0 = cands[k]
            f = lambda p: worstQ(Y, D, Q0 @ mat(p))
            res = minimize(f, np.zeros(6), method='Nelder-Mead', options={'maxiter': 1500, 'initial_simplex': 0.3 * np.vstack([np.zeros(6), np.eye(6)])})
            v, Qb = (res.fun, Q0 @ mat(res.x)) if res.fun < vals[k] else (vals[k], Q0)
            if v < best[0]: best = (v, Qb)
    return best
sample = [haar() for _ in range(int(sys.argv[6]) if len(sys.argv) > 6 else 64)]
def bad_pairs(Q):
    cl = cellsQ(P, Q); m = cl[far[:, 0]] == cl[far[:, 1]]; return far[m]
X = None
for rnd in range(ROUNDS):
    S = Cadical153(); top = n
    for v in range(3): S.add_clause([v + 1])
    for i, j in over: S.add_clause([-int(i + 1), -int(j + 1)])
    for Q in sample:
        bp = bad_pairs(Q); lits = []
        for i, j in bp:
            top += 1; S.add_clause([-top, int(i + 1)]); S.add_clause([-top, int(j + 1)]); lits.append(top)
        S.add_clause(lits if lits else [])
    if not S.solve():
        log(rnd=rnd, master='UNSAT', sample=len(sample)); break
    m = S.get_model(); X = np.flatnonzero(np.array(m[:n]) > 0); S.delete()
    Y = P[X]; v, Q = defend(Y)
    log(rnd=rnd, master='SAT', sample=len(sample), X=len(X), best_central_fan=round(float(v), 5))
    np.save(OUT + '_X.npy', Y)
    if v >= T:
        v2, Q2 = defend(Y, 40000, 40)
        log(rnd=rnd, confirm=round(float(v2), 5))
        if v2 >= T: log(rnd=rnd, BARRIER_CANDIDATE=True, X=len(X)); break
        Q = Q2
    sample.append(Q)
    for _ in range(3): sample.append(Q @ mat(rng.normal(scale=0.05, size=6)))
np.save(OUT + '_Q.npy', np.array(sample))
log(end=True, sample=len(sample))
