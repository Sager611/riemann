#!/usr/bin/env python3
"""grow38.py (agent ub38): greedy augmentation of an admissible set to raise E_1 (Haar central fans), from a seed .npy
(columns x1..x4, owner; owner = -1 for contacts, else index of the unit partner). Candidates: c = h + u (|u| = 1) for random hubs h,
both interior (u random) and on the circumsphere (|c| = R), feasible = inside the ball and within 1 of every point. Gain = newly bad
(rotation, cell) slots on a training sample; the best candidate per round is added. Fresh-sample E_1 reported at the end.
Usage: grow38.py SEED.npy r ROUNDS NCAND NH OUT.npy"""
import sys, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, V5
seed, r, ROUNDS, NCAND, NH, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
Z = np.load(seed); X = Z[:, :4].copy(); own = Z[:, 4].astype(int).copy(); R = np.sqrt(r); c0 = (2 * r - 1) / (2 * r)
rng = np.random.default_rng(17)
Qs = haar(NH, rng); A = np.einsum('kd,ned->nke', V5, Qs)  # (NH,5,4)
def cell_of(P): return np.argmax(np.einsum('pd,nkd->pnk', P, A), 2)  # (npts, NH)
CL = cell_of(X)
pairs = [(int(o), i) for i, o in enumerate(own) if o >= 0]
bad = np.zeros((NH, 5), bool)
for h, j in pairs:
    s = CL[h] == CL[j]; bad[s, CL[j][s]] = True
print('start: points %d, train E %.4f' % (len(X), bad.sum() / NH), flush=True)
t0 = time.time()
def feasible(C):
    ok = (C ** 2).sum(1) <= r + 1e-12
    nX = (X ** 2).sum(1)
    for s in range(0, len(X), 2000):
        D2 = (C ** 2).sum(1)[:, None] + nX[None, s:s + 2000] - 2 * C @ X[s:s + 2000].T
        ok &= np.all(D2 <= 1 + 1e-12, 1)
    return ok
for it in range(ROUNDS):
    hubs = rng.integers(0, len(X), size=NCAND)
    U = rng.normal(size=(NCAND, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    C1 = X[hubs] + U
    # sphere partners of the hubs that lie on the circumsphere: c = R(c0' h^ + s w) needs |h| = R; for interior hubs project
    hn = np.linalg.norm(X[hubs], axis=1); hh = X[hubs] / hn[:, None]
    W = rng.normal(size=(NCAND, 4)); W -= (W * hh).sum(1)[:, None] * hh; W /= np.linalg.norm(W, axis=1, keepdims=True)
    # point on S(0,R) at distance 1 from hub: <c, h> = (R^2 + |h|^2 - 1)/2
    ch = (r + hn ** 2 - 1) / (2 * hn * R)
    okc = np.abs(ch) <= 1
    C2 = R * (ch[:, None] * hh + np.sqrt(np.maximum(1 - ch ** 2, 0))[:, None] * W)
    C = np.vstack([C1, C2[okc]]); H = np.r_[hubs, hubs[okc]]
    f = feasible(C); C = C[f]; H = H[f]
    if len(C) == 0: print('no feasible candidate', flush=True); break
    CC = cell_of(C)  # (nc, NH)
    same = CC == CL[H]
    gain = np.array([np.sum(~bad[same[i], CC[i][same[i]]]) for i in range(len(C))])
    b = int(np.argmax(gain))
    if gain[b] <= 0: print('round %d: no gain' % it, flush=True); continue
    X = np.vstack([X, C[b]]); own = np.r_[own, H[b]]; CL = np.vstack([CL, CC[b]])
    s = same[b]; bad[s, CC[b][s]] = True
    if it % 20 == 0: print('round %d: points %d, gain %d, train E %.4f, feasible cands %d, %.0f s' % (it, len(X), gain[b], bad.sum() / NH, len(C), time.time() - t0), flush=True)
np.save(out, np.hstack([X, own[:, None]]))
# fresh evaluation
rg = np.random.default_rng(12345); E = 0.0; NF = 6000
I = own[own >= 0]; J = np.nonzero(own >= 0)[0]
for s0 in range(0, NF, 1000):
    Q2 = haar(1000, rg); A2 = np.einsum('kd,ned->nke', V5, Q2); CLf = np.argmax(np.einsum('pd,nkd->npk', X, A2), 2)
    sm = CLf[:, I] == CLf[:, J]
    for k in range(5): E += (sm & (CLf[:, J] == k)).any(1).sum()
D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0)) if len(X) < 4000 else None
print('final: points %d, train E %.4f, FRESH E_1 %.4f, max dist %s' % (len(X), bad.sum() / NH, E / NF, None if D is None else round(float(D.max()), 12)), flush=True)

