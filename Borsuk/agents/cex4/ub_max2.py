#!/usr/bin/env python3
"""cex4: E_1 maximiser with MANY candidate vertices (falsifier of open3b's UB(1)): pool = contacts + NV random circumsphere
vertices v in Omega_3 + NPV points on each partner sphere Sigma_v (exactly 120 deg from v) + NP free sphere points; far pairs =
|x - y|^2 >= 1 - 2e-9 (exact diametral pairs only); greedy admissible selection maximising covered (fan, cell) items on NK
training fans; fresh E_1 reported.  Usage: ub_max2.py NV NPV NP NK SEED OUT"""
import sys, json, time, numpy as np
def _haar4(rng):
    """Haar-distributed 4x4 orthogonal matrix (QR of a Gaussian with the sign correction of diag(R))."""
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))

NV, NPV, NP, NK, SEED, OUT = [int(a) for a in sys.argv[1:6]] + [sys.argv[6]]
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); t0 = time.time()
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
def sph(n):
    d = rng.normal(size=(4 * n, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); P = d * R; return P[(d2(P, CT) <= 1 + 1e-12).all(1)][:n]
V = np.vstack([CT, sph(NV)]); parts = [V]
for v in V:
    vh = v / R; B = np.linalg.svd(vh[None])[2][1:]; e = rng.normal(size=(NPV, 3)); e /= np.linalg.norm(e, axis=1, keepdims=True)
    S = R * (-0.5 * vh[None] + (np.sqrt(3) / 2) * e @ B); parts.append(S[(d2(S, CT) <= 1 + 1e-12).all(1)])
parts.append(sph(NP)); Pool = np.vstack(parts); n = len(Pool)
far = np.zeros((n, n), bool); comp = np.zeros((n, n), bool)
for s in range(0, n, 1000):
    D = d2(Pool[s:s + 1000], Pool); far[s:s + 1000] = D >= 1 - 2e-9; comp[s:s + 1000] = D <= 1 + 1e-12
np.fill_diagonal(far, False)
Qs = [_haar4(rng) for _ in range(NK)]
cells = np.array([np.argmax(Pool @ (V5 @ Q.T).T, 1) for Q in Qs], dtype=np.int8)
chosen = [0, 1, 2]; alive = comp[[0, 1, 2]].all(0); alive[[0, 1, 2]] = False; covered = np.zeros((NK, 5), bool)
log = open(OUT + '.jsonl', 'a')
def gain(z):
    partners = [x for x in chosen if far[z, x]]
    if not partners: return 0, None
    cz = cells[:, z]; new = np.zeros((NK, 5), bool)
    for x in partners:
        same = cells[:, x] == cz; new[np.flatnonzero(same), cz[same]] = True
    new &= ~covered; return int(new.sum()), new
while True:
    cand = np.flatnonzero(alive)
    if len(cand) == 0: break
    best = (0, None, None)
    for z in cand[rng.permutation(len(cand))[:800]]:
        g, new = gain(z)
        if g > best[0]: best = (g, z, new)
    if best[1] is None:
        # seed: add the alive point with most far partners among alive points (a future vertex or partner)
        z = cand[np.argmax(far[np.ix_(cand, cand)].sum(1))]
        if far[z, cand].sum() == 0: break
        chosen.append(int(z)); alive &= comp[z]; alive[z] = False; continue
    z = best[1]; chosen.append(int(z)); covered |= best[2]; alive &= comp[z]; alive[z] = False
    log.write(json.dumps({'n': len(chosen), 'train_E1': round(float(covered.sum() / NK), 4), 'sec': round(time.time() - t0, 1)}) + '\n'); log.flush()
X = Pool[chosen]; np.save(OUT + '_X.npy', X)
# fresh E_1
fresh = [_haar4(rng) for _ in range(3000)]
n2 = (X * X).sum(1); D = n2[:, None] + n2[None] - 2 * X @ X.T; I, J = np.nonzero(np.triu(D >= 1 - 2e-9, 1)); cnt = 0
for Q in fresh:
    S = X @ (V5 @ Q.T).T; inc = S >= S.max(1, keepdims=True) - 1e-12; cnt += (inc[I] & inc[J]).any(0).sum()
print(json.dumps({'n': len(chosen), 'pool': n, 'exact_pairs': int(len(I)), 'train_E1': round(float(covered.sum() / NK), 4), 'fresh_E1': round(cnt / len(fresh), 4), 'sec': round(time.time() - t0, 1)}))
