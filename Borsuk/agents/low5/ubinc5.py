"""ubinc5.py — agent low5: open3b's ubinc.py adapted to any contact set (BODY.json {r, P}); outputs into OUTPREFIX.
ubinc.py - incremental NLP adversary against lemma UB(T) (open3b): maximise E_Q[#closed cells containing a pair >= T] (Haar sample)
by targeting (rotation, cell) slots that are not yet bad.  (Adapted from incblock.py.)
OLD DOC: incremental NLP adversary against the MEASURE of good central fans (open3b; falsification test of CF0 via Lemma FF*):
a single growing admissible X; each step picks B currently-good rotations of a fixed Haar sample and places new points (SLSQP, X kept
fixed) so that each picked rotation gets a pair at distance >= T in one closed cell (one endpoint may be an existing point).
Reports P_good on the training sample and on a fresh sample.  Usage: incblock.py T NROT B STEPS SEED"""
import sys, time, json
import numpy as np
from scipy.optimize import minimize
# Usage: ubinc5.py BODY.json T NROT B STEPS SEED OUTPREFIX [START.npy|none] [REFRESH]
BODY = json.load(open(sys.argv[1])); P = np.array(BODY['P'], float); R = float(np.sqrt(BODY['r']))
T, NROT, B0, STEPS, seed = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]); OUTP = sys.argv[7]
START = sys.argv[8] if len(sys.argv) > 8 and sys.argv[8] != 'none' else None; REFRESH = int(sys.argv[9]) if len(sys.argv) > 9 else 0
rng = np.random.default_rng(seed); t0 = time.time()
class _C:
    @staticmethod
    def dist2(X, Y=None):
        Y = X if Y is None else Y; return np.maximum((X * X).sum(1)[:, None] + (Y * Y).sum(1)[None] - 2 * X @ Y.T, 0)
    @staticmethod
    def admissible(X, tol):
        return bool(np.all((X * X).sum(1) <= R * R + tol) and np.all(_C.dist2(X) <= 1 + tol))
c3b = _C
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M_ = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M_); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, haar(NROT)); FRESH = np.einsum('kd,ned->nke', V5, haar(5000))
def bad_slots(X, DS):
    S = np.einsum('pd,nkd->npk', X, DS); top = S.max(2, keepdims=True); inc = S >= top - 1e-9       # closed cells (n, p, 5)
    D2 = c3b.dist2(X); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1)); bad = np.zeros((len(DS), 5), bool)
    for s in range(0, len(I), 500):
        bad |= np.any(inc[:, I[s:s + 500]] & inc[:, J[s:s + 500]], 1)
    return bad
X = np.load(START)[:, :4] if START else P.copy(); bad = bad_slots(X, DIRS); tried = np.zeros_like(bad)
def sample_pts(n):
    Y = rng.normal(size=(n, 4)); Y /= np.linalg.norm(Y, axis=1, keepdims=True); Y *= R * rng.uniform(0.85, 1, (n, 1)) ** 0.5
    return Y[np.all(c3b.dist2(Y, P) <= 1, 1)]
def try_batch(Xc, rots, kforce):
    """greedy init then SLSQP: for each rotation r a pair (a, b) in one cell; a may be an existing point (fixed) or new."""
    Bn = len(rots); newpts = []; spec = []     # spec: (rot, cell, idx_a or None, newidx_b)
    Y = sample_pts(6000); Y = Y[np.all(c3b.dist2(Y, Xc) <= 1.0, 1)]
    if len(Y) < 4: return None
    for r, kf in zip(rots, kforce):
        D = DIRS[r]; clY = np.argmax(Y @ D.T, 1); clX = np.argmax(Xc @ D.T, 1); NP = np.array(newpts) if newpts else np.zeros((0, 4))
        pen = np.sum(np.maximum(np.sqrt(c3b.dist2(Y, NP)) - 1, 0), 1) if len(NP) else np.zeros(len(Y))
        best = None
        # option 1: existing point + new point
        DXY = np.sqrt(c3b.dist2(Xc, Y))
        ok = (DXY >= 0.95) & (clX[:, None] == clY[None, :]) & (clY[None, :] == kf)
        if ok.any():
            sc = np.where(ok, -DXY + pen[None, :], np.inf); i, j = np.unravel_index(np.argmin(sc), sc.shape)
            best = (sc[i, j], ('old', i, Y[j], clY[j]))
        if best is None or best[0] > -0.98:
            for k in (kf,):
                Yk = Y[clY == k]; pk = pen[clY == k]
                if len(Yk) < 2: continue
                o = np.argsort(pk)[:250]; Yk, pk = Yk[o], pk[o]
                Dm = np.sqrt(c3b.dist2(Yk)); okk = (Dm >= 0.95) & (Dm <= 1)
                if not okk.any(): continue
                sc = np.where(okk, -Dm + pk[:, None] + pk[None, :], np.inf); i, j = np.unravel_index(np.argmin(sc), sc.shape)
                if best is None or sc[i, j] < best[0]: best = (sc[i, j], ('new', Yk[i], Yk[j], k))
        if best is None: return None
        b = best[1]
        if b[0] == 'old': spec.append((r, b[3], int(b[1]), len(newpts))); newpts.append(b[2])
        else: spec.append((r, b[3], None, len(newpts))); newpts += [b[1], b[2]]
    Z0 = np.array(newpts); nz = len(Z0)
    iu = np.triu_indices(nz, 1)
    def unpack(v): return v[:-1].reshape(nz, 4), v[-1]
    def far(v):
        Z, t = unpack(v); out = []
        for r, k, ia, ib in spec:
            a = Xc[ia] if ia is not None else Z[ib + 1]; out.append(np.sum((a - Z[ib]) ** 2) - t)
        return np.array(out)
    def comp(v):
        Z, t = unpack(v); return np.r_[(1 - c3b.dist2(Z))[iu], (1 - c3b.dist2(Z, Xc)).ravel(), R * R - np.sum(Z * Z, 1)]
    def cell(v):
        Z, t = unpack(v); out = []
        for r, k, ia, ib in spec:
            D = DIRS[r]; G = (D[k] - D[np.arange(5) != k]).T
            out.append(Z[ib] @ G)
            if ia is None: out.append(Z[ib + 1] @ G)
        return np.concatenate(out)
    cons = [{'type': 'ineq', 'fun': f} for f in (far, comp, cell)]
    res = minimize(lambda v: -v[-1], np.r_[Z0.ravel(), 0.5], method='SLSQP', constraints=cons, options={'maxiter': 200, 'ftol': 1e-11})
    Z, t = unpack(res.x)
    if np.all(comp(res.x) >= -1e-9) and np.all(cell(res.x) >= -1e-9) and t >= T * T: return Z
    return None
B = B0
for step in range(STEPS):
    if REFRESH and step > 0 and step % REFRESH == 0:
        DIRS = np.einsum('kd,ned->nke', V5, haar(NROT)); bad = bad_slots(X, DIRS); tried = np.zeros_like(bad)
    G = np.argwhere(~bad & ~tried)
    if len(G) == 0: tried[:] = False; G = np.argwhere(~bad)
    sel = G[rng.choice(len(G), size=min(B, len(G)), replace=False)]
    Z = try_batch(X, sel[:, 0], sel[:, 1])
    if Z is None:
        if B == 1: tried[sel[0, 0], sel[0, 1]] = True
        B = max(1, B // 2)
    else:
        X = np.vstack([X, Z]); bad = bad_slots(X, DIRS); B = min(B0, B * 2)
    if step % 10 == 0:
        print(f'step {step}: n={len(X)} B={B} E[#bad cells](train)={bad.sum(1).mean():.4f} P_good={np.mean(bad.sum(1)==0):.4f}  {time.time()-t0:.0f}s', flush=True)
bf = bad_slots(X, FRESH)
print(json.dumps({'final': True, 'body': sys.argv[1], 'T': T, 'n': len(X), 'E_train': round(float(bad.sum(1).mean()), 4), 'E_fresh': round(float(bf.sum(1).mean()), 4), 'P_good_fresh': round(float(np.mean(bf.sum(1) == 0)), 4), 'admissible': c3b.admissible(X, 1e-7), 'sec': round(time.time() - t0)}), flush=True)
np.save(OUTP + '_X.npy', X)




