#!/usr/bin/env python3
"""cex4: CEGAR for open3b's Lemma FF with central simplex fans.  Adversary = discrete blocking search with LAZY conflicts:
per fan NC sampled bad pairs (same closed cell, shell, |x - y| >= T, both in Omega_3); SAT picks one per fan; violated cross
distances (> 1) are added as clauses until a conflict-free choice (-> exact-constraint repair -> verified blocking
configuration) or UNSAT (no blocking among the candidates).  Defender = strong central-fan search on the blocking configuration;
its fan joins the family.  Usage: ff_cegar.py FAMILY.npy|none T NS NC ROUNDS SEED OUT"""
import sys, json, time, numpy as np
def _haar4(rng):
    """Haar-distributed 4x4 orthogonal matrix (QR of a Gaussian with the sign correction of diag(R))."""
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))

from pysat.solvers import Cadical153
from scipy.optimize import minimize
from scipy.linalg import expm
FAM, T, NS, NC, ROUNDS, SEED, OUT = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); t0 = time.time(); logf = open(OUT + '.jsonl', 'a')
def log(**k): k['sec'] = round(time.time() - t0, 1); logf.write(json.dumps(k) + '\n'); logf.flush()
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])   # closed-form regular simplex (machine independent)
rho = np.sqrt(T * T - 5 * R2 / 9) - 2 * R / 3
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
def haar(): return _haar4(rng)
def candidates(u):
    out = []
    for k in range(5):
        pts = []; n = 0
        while n < NS:
            d = u[k] + rng.normal(scale=0.9, size=(4 * NS, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True)
            d = d[np.argmax(d @ u.T, 1) == k]; r = rho + (R - rho) * np.sqrt(rng.uniform(size=len(d)))
            P = d * r[:, None]; P = P[(d2(P, CT) <= 1).all(1)]; pts.append(P); n += len(P)
        P = np.vstack(pts)[:NS]; II, JJ = [], []
        for s0 in range(0, len(P), 500):
            D = d2(P[s0:s0 + 500], P); a, b = np.nonzero((D >= T * T) & (D <= 1 + 1e-12)); a = a + s0; kp = a < b; II.append(a[kp]); JJ.append(b[kp])
        I = np.concatenate(II); J = np.concatenate(JJ)
        if len(I): sel = rng.choice(len(I), min(len(I), NC), replace=False); out.append(np.stack([P[I[sel]], P[J[sel]]], 1))
    return np.vstack(out) if out else np.zeros((0, 2, 4))
def cellrows(u):
    return np.array([[u[k] - u[j] for j in range(5) if j != k] for k in range(5)])
def block(fam, cands):
    M = len(fam); sizes = [len(c) for c in cands]; off = np.cumsum([0] + sizes); var = lambda m, i: int(off[m] + i + 1)
    S = Cadical153()
    for m in range(M): S.add_clause([var(m, i) for i in range(sizes[m])])
    added = 0
    while True:
        if not S.solve(): S.delete(); return None, added
        mod = np.array(S.get_model()); ch = [int(np.flatnonzero(mod[off[m]:off[m + 1]] > 0)[0]) for m in range(M)]
        P = np.vstack([cands[m][ch[m]] for m in range(M)])          # (2M, 4): rows 2m, 2m+1
        D = d2(P, P) > 1 + 1e-12; viol = np.argwhere(np.triu(D, 1)); new = 0
        for a, b in viol:
            ma, mb = a // 2, b // 2
            if ma == mb: continue
            S.add_clause([-var(ma, ch[ma]), -var(mb, ch[mb])]); new += 1
        # also block neighbours: candidates of mb conflicting with the chosen pair of ma (vectorised, a few per step)
        if new == 0: break
        added += new
        for a, b in viol[:64]:
            ma, mb = a // 2, b // 2
            if ma == mb: continue
            Cb = cands[mb].reshape(-1, 4); bad = (d2(cands[ma][ch[ma]], Cb) > 1 + 1e-12).reshape(2, sizes[mb], 2).any(axis=(0, 2))
            for j in np.flatnonzero(bad): S.add_clause([-var(ma, ch[ma]), -var(mb, int(j))])
            added += int(bad.sum())
    S.delete()
    X = np.array([cands[m][ch[m], 0] for m in range(M)]); Y = np.array([cands[m][ch[m], 1] for m in range(M)])
    W = [cellrows(Q) for Q in fam]
    def pen(z):
        Pz = z.reshape(2 * M, 4); A = np.vstack([CT, Pz]); f = 0.0
        f += (np.triu(np.maximum(d2(A, A) - 1 + 1e-7, 0), 1) ** 2).sum() + (np.maximum((A * A).sum(1) - R2 + 1e-9, 0) ** 2).sum()
        f += (np.maximum(T * T + 1e-6 - ((Pz[:M] - Pz[M:]) ** 2).sum(1), 0) ** 2).sum()
        for m in range(M):
            hx = W[m] @ Pz[m]; hy = W[m] @ Pz[M + m]
            f += min(((np.minimum(hx[k] - 1e-9, 0)) ** 2).sum() + ((np.minimum(hy[k] - 1e-9, 0)) ** 2).sum() for k in range(5))
        return f
    r = minimize(pen, np.vstack([X, Y]).ravel(), method='L-BFGS-B', options={'maxiter': 20000})
    Pz = r.x.reshape(2 * M, 4); A = np.vstack([CT, Pz])
    ok = d2(A, A).max() <= 1 + 1e-12 and (A * A).sum(1).max() <= R2 + 1e-12 and (((Pz[:M] - Pz[M:]) ** 2).sum(1) >= T * T).all()
    ok = ok and all(any((W[m][k] @ Pz[m] >= 0).all() and (W[m][k] @ Pz[M + m] >= 0).all() for k in range(5)) for m in range(M))
    return (A if ok else 'repair_failed'), added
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
fam0 = np.load(FAM) if FAM != 'none' else np.array([haar() for _ in range(8)])
fam = [f if f.shape == (5, 4) else V5 @ f.T for f in fam0]      # fans as explicit 5 x 4 direction matrices
cands = [candidates(Q) for Q in fam]
log(start=True, family=len(fam), T=T, rho=round(rho, 4), cand_min=min(len(c) for c in cands))
for rnd in range(ROUNDS):
    A, added = block(fam, cands)
    if A is None:
        log(rnd=rnd, family=len(fam), blocking='UNSAT among candidates', lazy=added); np.save(OUT + '_family.npy', np.array(fam)); break
    if isinstance(A, str): log(rnd=rnd, family=len(fam), blocking=A, lazy=added); break
    v, Q = defend(A); np.save(OUT + '_lastblock.npy', A)
    log(rnd=rnd, family=len(fam), blocking=len(A), lazy=added, best_central_fan=round(float(v), 5))
    if v >= T: log(rnd=rnd, CANDIDATE_BARRIER=True); np.save(OUT + '_barrier.npy', A); break
    fam.append(V5 @ Q.T); cands.append(candidates(fam[-1])); np.save(OUT + '_family.npy', np.array(fam))
log(end=True, family=len(fam))
