"""starpolish.py — local search on an exact-unit-pair (E_1) adversary (agent low5; NUMERICAL, exactifiable): repeatedly moves leaf
points x_j = y_owner + u_j along their unit sphere (u_j random perturbations, feasibility with margin MARG) to maximise the number of
bad (rotation, cell) slots of a Haar training sample, then tries greedy additions (as starub5/treeub5). Usage:
starpolish.py CONF.json IN.npz OUT.npz NROT PASSES seed [MARG=1e-6]"""
import sys, json, time, numpy as np
J = json.load(open(sys.argv[1])); P = np.array(J['P'], float); r = float(J['r']); Z0 = np.load(sys.argv[2]); OUT = sys.argv[3]
NROT, PASSES, seed = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]); MARG = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-6
rng = np.random.default_rng(seed); t0 = time.time()
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, haar(NROT)); FRESH = np.einsum('kd,ned->nke', V5, haar(20000))
def cellsets(Y, DS=None, tol=1e-12):
    DS = DIRS if DS is None else DS; S = np.einsum('pd,nkd->npk', Y, DS); return S >= S.max(2, keepdims=True) - tol
X = [x for x in Z0['X']]; owner = [int(a) for a in Z0['owner']]
INC = [cellsets(np.array([x]))[:, 0, :] for x in X]
def pb(j): return INC[5 + j] & INC[owner[j]]
cnt = np.zeros((NROT, 5), np.int32)
for j in range(len(owner)): cnt += pb(j)
def nbad(): return int((cnt > 0).sum())
children = set(owner)
def feasible(Zc, j, par):
    Xa = np.array(X); ok = (Zc * Zc).sum(1) <= r - MARG
    D2 = ((Zc[:, None] - Xa[None]) ** 2).sum(2); D2[:, par] = 0
    if 5 + j < len(Xa): D2[:, 5 + j] = 0
    return ok & (D2 <= 1 - MARG).all(1)
def cap_dirs(y, n, base=None, scale=None):
    ny = np.linalg.norm(y); c = (r - MARG - ny * ny - 1) / 2; w = -y / ny; cmin = max(-c / ny, -1.0)
    if base is not None:
        Uc = base + scale * rng.normal(size=(n, 4)); Uc /= np.linalg.norm(Uc, axis=1, keepdims=True); return Uc[(Uc @ w) >= cmin]
    cth = rng.uniform(cmin, 1, size=(n, 1)); Uc = rng.normal(size=(n, 4)); Uc -= (Uc @ w)[:, None] * w
    Uc /= np.linalg.norm(Uc, axis=1, keepdims=True); return cth * w + np.sqrt(np.maximum(1 - cth ** 2, 0)) * Uc
hist = [nbad()]
for ps in range(PASSES):
    moved = 0
    for j in rng.permutation(len(owner)):
        if 5 + j in children: continue
        par = owner[j]; y = X[par]; u0 = X[5 + j] - y
        Uc = np.vstack([cap_dirs(y, 120, u0, 0.05), cap_dirs(y, 120, u0, 0.2), cap_dirs(y, 60)])
        Zc = y + Uc; Zc = Zc[feasible(Zc, j, par)]
        if len(Zc) == 0: continue
        old = pb(j); base = cnt - old; cur = int((cnt > 0).sum())
        IZ = cellsets(Zc); PB = IZ & INC[par][:, None, :]               # (n, m, 5)
        tot = ((base[:, None, :] + PB) > 0).sum((0, 2)); k = int(np.argmax(tot))
        if tot[k] > cur:
            X[5 + j] = Zc[k]; INC[5 + j] = IZ[:, k, :]; cnt = base + PB[:, k, :]; moved += 1
    # greedy additions from contacts (stars)
    added = 0
    for _ in range(40):
        best = (0, None, None)
        for a in range(5):
            Uc = cap_dirs(P[a], 800); Zc = P[a] + Uc
            Zc = Zc[feasible(Zc, len(owner), a)] if True else Zc
            if len(Zc) == 0: continue
            g = ((cellsets(Zc) & INC[a][:, None, :]) & ~(cnt > 0)[:, None, :]).sum((0, 2)); k = int(np.argmax(g))
            if g[k] > best[0]: best = (int(g[k]), a, Zc[k])
        if best[1] is None: break
        X.append(best[2]); owner.append(best[1]); INC.append(cellsets(best[2][None])[:, 0, :]); cnt += pb(len(owner) - 1); added += 1
    hist.append(nbad())
    print(json.dumps({'pass': ps, 'moved': moved, 'added': added, 'n': len(X), 'E1_train': round(hist[-1] / NROT, 4), 'sec': round(time.time() - t0)}), flush=True)
Xa = np.array(X); ow = np.array(owner)
F = np.concatenate([cellsets(Xa[c0:c0 + 100], FRESH) for c0 in range(0, len(Xa), 100)], axis=1); badf = np.zeros((20000, 5), bool)
for j, q in enumerate(ow): badf |= F[:, 5 + j, :] & F[:, q, :]
np.savez(OUT, X=Xa, owner=ow, r=r)
print(json.dumps({'final': True, 'conf': sys.argv[1], 'n': len(Xa), 'E1_train': round(hist[-1] / NROT, 4), 'E1_fresh': round(float(badf.sum(1).mean()), 4), 'P_good_fresh': round(float((badf.sum(1) == 0).mean()), 4), 'sec': round(time.time() - t0)}))
