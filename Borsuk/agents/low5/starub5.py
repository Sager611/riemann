"""starub5.py — exact-unit-pair (E_1) adversary for UB(1) at a five-contact configuration (agent low5; NUMERICAL, exactifiable).
X = contacts + 'star points' x = p_a + u (|u| = 1, so |x - p_a| = 1 EXACTLY after choosing u rational), all other distances <= 1 - MARG,
|x|^2 <= r - MARG. Diametral pairs = (p_a, star point of a) (other pairs < 1). Greedy: each step adds the feasible star point that makes
the most currently-good (rotation, cell) slots of a fixed Haar sample bad (closed cells: p_a and x in one cell). Reports E_1 on the
training sample and on a fresh one. Usage: starub5.py CONF.json NROT STEPS seed OUT.npz [MARG=1e-9]"""
import sys, json, time, numpy as np
J = json.load(open(sys.argv[1])); P = np.array(J['P'], float); r = float(J['r']); NROT, STEPS, seed, OUT = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
MARG = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-9; rng = np.random.default_rng(seed); t0 = time.time()
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, haar(NROT)); FRESH = np.einsum('kd,ned->nke', V5, haar(20000))
def cellsets(Y, DS, tol=1e-12):
    S = np.einsum('pd,nkd->npk', Y, DS); top = S.max(2, keepdims=True); return S >= top - tol       # (n, p, 5) closed-cell incidence
IC = cellsets(P, DIRS)                                   # contacts' incidence (n, 5, 5)
bad = np.zeros((NROT, 5), bool); X = [p for p in P]; owner = []   # owner[a] for star points
def feasible(Z, a, Xs):
    ok = ((Z * Z).sum(1) <= r - MARG)
    for b in range(5):
        if b != a: ok &= ((Z - P[b]) ** 2).sum(1) <= 1 - MARG
    if len(Xs) > 5:
        Xn = np.array(Xs[5:]); ok &= (((Z[:, None] - Xn[None]) ** 2).sum(2) <= 1 - MARG).all(1)
    return ok
# cap of admissible unit directions around -p_a: <p_a, u> <= (r - 1 - r)/2 = -1/2 is |x|^2 <= r
for step in range(STEPS):
    best = (0, None, None)
    for a in range(5):
        pa = P[a]; w = -pa / np.linalg.norm(pa)
        U = rng.normal(size=(1500, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        cth = rng.uniform(1 / (2 * np.sqrt(r)), 1, size=(1500, 1)); U = cth * w + np.sqrt(1 - cth ** 2) * (U - (U @ w)[:, None] * w) / np.linalg.norm(U - (U @ w)[:, None] * w, axis=1, keepdims=True)
        Z = pa + U; Z = Z[feasible(Z, a, X)]
        if len(Z) == 0: continue
        gain = np.zeros(len(Z), np.int64)
        for c0 in range(0, len(Z), 300):
            IZ = cellsets(Z[c0:c0 + 300], DIRS)            # (n, m, 5)
            gain[c0:c0 + 300] = ((IZ & IC[:, a:a + 1, :]) & ~bad[:, None, :]).sum((0, 2))
        k = int(np.argmax(gain))
        if gain[k] > best[0]: best = (int(gain[k]), a, Z[k])
    if best[1] is None: break
    a, z = best[1], best[2]; X.append(z); owner.append(a)
    bad |= (cellsets(z[None], DIRS)[:, 0, :] & IC[:, a, :])
    if step % 20 == 0: print(json.dumps({'step': step, 'n': len(X), 'E1_train': round(float(bad.sum(1).mean()), 4), 'sec': round(time.time() - t0)}), flush=True)
Xa = np.array(X); ow = np.array(owner, dtype=int)
ICf = cellsets(P, FRESH); badf = np.zeros((20000, 5), bool)
for z, a in zip(Xa[5:], ow): badf |= (cellsets(z[None], FRESH)[:, 0, :] & ICf[:, a, :])
del ICf
np.savez(OUT, X=Xa, owner=ow, r=r)
print(json.dumps({'final': True, 'conf': sys.argv[1], 'r': r, 'n': len(Xa), 'stars': np.bincount(ow, minlength=5).tolist(), 'E1_train': round(float(bad.sum(1).mean()), 4), 'E1_fresh': round(float(badf.sum(1).mean()), 4), 'P_good_fresh': round(float((badf.sum(1) == 0).mean()), 4), 'sec': round(time.time() - t0)}))
