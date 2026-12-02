#!/usr/bin/env python3
"""cex4: adversary for open3b's lemma UB(T): greedily build an ADMISSIBLE set maximising the number of (rotation, cell) items
(training sample of NK Haar central fans) whose closed cell contains a far pair (>= T); report the FRESH E[# bad cells].
Pool: NP points of the circumsphere inside Omega_3 (directions uniform) + NS points on each partner sphere S_v (120 deg from
contact v) + optional shell interior points.  Usage: ub_max.py T NP NS NK SEED OUT"""
import sys, json, time, numpy as np
def _haar4(rng):
    """Haar-distributed 4x4 orthogonal matrix (QR of a Gaussian with the sign correction of diag(R))."""
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))

T, NP, NSV, NK, SEED, OUT = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rng = np.random.default_rng(SEED); R2 = 1 / 3; R = np.sqrt(R2); t0 = time.time()
ang = np.radians([90, 210, 330]); CT = np.c_[R * np.cos(ang), R * np.sin(ang), np.zeros((3, 2))]
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
def d2(A, B): return np.maximum((A * A).sum(1)[:, None] + (B * B).sum(1)[None] - 2 * A @ B.T, 0)
d = rng.normal(size=(NP * 3, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); P = d * R
P = P[(d2(P, CT) <= 1 + 1e-12).all(1)][:NP]
parts = [CT, P]
for v in range(3):                      # partner sphere S_v: points at angle 120 deg from contact v (unit sphere: <x, v^> = -1/2)
    vh = CT[v] / R; B = np.linalg.svd(vh[None])[2][1:]
    e = rng.normal(size=(NSV, 3)); e /= np.linalg.norm(e, axis=1, keepdims=True)
    parts.append(R * (-0.5 * vh[None] + (np.sqrt(3) / 2) * e @ B))
Pool = np.vstack(parts); Pool = Pool[(d2(Pool, CT) <= 1 + 1e-9).all(1) | (np.arange(len(Pool)) < 3)]; n = len(Pool)
D2 = d2(Pool, Pool).astype(np.float32); far = (D2 >= np.float32(T * T - 1e-6)); np.fill_diagonal(far, False); comp = D2 <= np.float32(1 + 1e-7); del D2
Qs = [_haar4(rng) for _ in range(NK)]
cells = np.array([np.argmax(Pool @ (V5 @ Q.T).T, 1) for Q in Qs], dtype=np.int8)      # (NK, n)
chosen = [0, 1, 2]; alive = comp[[0, 1, 2]].all(0); alive[[0, 1, 2]] = False
covered = np.zeros((NK, 5), bool)
def gain(z):
    partners = [x for x in chosen if far[z, x]]
    if not partners: return 0, None
    cz = cells[:, z]; new = np.zeros((NK, 5), bool)
    for x in partners:
        same = cells[:, x] == cz; new[np.flatnonzero(same), cz[same]] = True
    new &= ~covered; return int(new.sum()), new
log = open(OUT + '.jsonl', 'a')
while True:
    cand = np.flatnonzero(alive)
    if len(cand) == 0: break
    best = (0, None, None)
    for z in cand[rng.permutation(len(cand))[:600]]:
        g, new = gain(z)
        if g > best[0]: best = (g, z, new)
    if best[1] is None:            # no gain: add a compatible point that has many far partners among alive (seed future pairs)
        z = cand[np.argmax(far[np.ix_(cand, cand)].sum(1))]; chosen.append(int(z)); alive &= comp[z]; alive[z] = False
        if len(chosen) > 4000: break
        continue
    z = best[1]; chosen.append(int(z)); covered |= best[2]; alive &= comp[z]; alive[z] = False
    log.write(json.dumps({'n': len(chosen), 'train_E': round(float(covered.sum() / NK), 4), 'sec': round(time.time() - t0, 1)}) + '\n'); log.flush()
X = Pool[chosen]; np.save(OUT + '_X.npy', X)
print(json.dumps({'n': len(chosen), 'train_E': round(float(covered.sum() / NK), 4), 'pool': n, 'sec': round(time.time() - t0, 1)}))
