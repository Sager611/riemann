"""treeub5ns.py — NO-STAR variant of treeub5.py (agent low5): unit pairs only between NON-contact points (contacts are never parents),
so it measures the non-star part of E_1. Seeds: 8 random admissible points in the shell.
treeub5.py — exact-unit-pair (E_1) adversary with a TREE of unit pairs (agent low5; NUMERICAL, exactifiable by exacttree5.py):
each new point is x = y + u with |u| = 1 for some existing point y (contact or earlier point), all other distances <= 1 - MARG,
|x|^2 <= r - MARG. Greedy on captured (rotation, cell) slots of a Haar sample (closed cells: y and x in one cell). Starts from an optional
star set (npz with X, owner). Usage: treeub5.py CONF.json NROT STEPS seed OUT.npz [MARG=1e-6] [START.npz]"""
import sys, json, time, numpy as np
J = json.load(open(sys.argv[1])); P = np.array(J['P'], float); r = float(J['r']); NROT, STEPS, seed, OUT = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
MARG = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-6; rng = np.random.default_rng(seed); t0 = time.time()
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, haar(NROT)); FRESH = np.einsum('kd,ned->nke', V5, haar(20000))
def cellsets(Y, DS, tol=1e-12):
    S = np.einsum('pd,nkd->npk', Y, DS); top = S.max(2, keepdims=True); return S >= top - tol
X = [p for p in P]; parent = []                         # parent[j] = index (into X) of the unit partner of point 5 + j
if len(sys.argv) > 7:
    Z0 = np.load(sys.argv[7]); X = [x for x in Z0['X']]; parent = [int(a) for a in Z0['owner']]
seeds = 0
while seeds < 8:
    z = rng.normal(size=4); z *= np.sqrt(r) * rng.uniform(0.9, 1.0) / np.linalg.norm(z)
    if z @ z <= r - MARG and (((np.array(X) - z) ** 2).sum(1) <= 1 - MARG).all(): X.append(z); parent.append(-1); seeds += 1
INC = [cellsets(np.array(X), DIRS)[:, i, :] for i in range(len(X))]
bad = np.zeros((NROT, 5), bool)
for j, pa in enumerate(parent):
    if pa >= 0: bad |= INC[5 + j] & INC[pa]
def feasible(Zc, par):
    Xa = np.array(X); ok = (Zc * Zc).sum(1) <= r - MARG
    D2 = ((Zc[:, None] - Xa[None]) ** 2).sum(2); D2[:, par] = 0          # the parent pair is exactly 1 by construction
    return ok & (D2 <= 1 - MARG).all(1)
for step in range(STEPS):
    best = (0, None, None)
    pars = list(rng.choice(np.arange(5, len(X)), size=min(25, len(X) - 5), replace=False))
    for par in pars:
        y = X[par]; ny = np.linalg.norm(y); c = (r - MARG - ny * ny - 1) / 2      # |y + u|^2 <= r - MARG  <=>  <y, u> <= c
        if ny < 1e-9 or c < -ny: continue
        w = -y / ny; cmin = max(-c / ny, -1.0)                                          # <w, u> >= cmin
        cth = rng.uniform(cmin, 1, size=(1000, 1)); Uc = rng.normal(size=(1000, 4)); Uc -= (Uc @ w)[:, None] * w
        Uc /= np.linalg.norm(Uc, axis=1, keepdims=True); Uc = cth * w + np.sqrt(np.maximum(1 - cth ** 2, 0)) * Uc
        Zc = y + Uc; Zc = Zc[feasible(Zc, par)]
        if len(Zc) == 0: continue
        gain = np.zeros(len(Zc), np.int64)
        for c0 in range(0, len(Zc), 300):
            IZ = cellsets(Zc[c0:c0 + 300], DIRS)
            gain[c0:c0 + 300] = ((IZ & INC[par][:, None, :]) & ~bad[:, None, :]).sum((0, 2))
        k = int(np.argmax(gain))
        if gain[k] > best[0]: best = (int(gain[k]), par, Zc[k])
    if best[1] is None: break
    par, z = best[1], best[2]; X.append(z); parent.append(par); INC.append(cellsets(z[None], DIRS)[:, 0, :])
    bad |= INC[-1] & INC[par]
    if step % 25 == 0: print(json.dumps({'step': step, 'n': len(X), 'E1_train': round(float(bad.sum(1).mean()), 4), 'sec': round(time.time() - t0)}), flush=True)
Xa = np.array(X); pa = np.array(parent)
F = np.concatenate([cellsets(Xa[c0:c0 + 100], FRESH) for c0 in range(0, len(Xa), 100)], axis=1); badf = np.zeros((20000, 5), bool)
for j, q in enumerate(pa):
    if q >= 0: badf |= F[:, 5 + j, :] & F[:, q, :]
np.savez(OUT, X=Xa, owner=pa, r=r)
print(json.dumps({'final': True, 'conf': sys.argv[1], 'r': r, 'n': len(Xa), 'unit_pairs': int((pa >= 0).sum()), 'E1_train': round(float(bad.sum(1).mean()), 4), 'E1_fresh': round(float(badf.sum(1).mean()), 4), 'P_good_fresh': round(float((badf.sum(1) == 0).mean()), 4), 'sec': round(time.time() - t0)}))
