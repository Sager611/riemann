#!/usr/bin/env python3
"""grow38L.py (agent ub38): greedy growth + large-neighbourhood search (LNS) for max Haar E_1 of admissible sets containing a fixed
seed (contacts and optional witness pairs). Points carry an owner (unit partner; -1 none). Candidates c = h + u (interior) and
circumsphere points at distance 1 from a random hub h; feasible = in the ball and within 1 of every point. LNS: drop the 25 % of
non-seed points with the smallest unique slot contribution (and their dependants), regrow; keep the best set. Fresh E_1 at the end.
Usage: grow38L.py SEED.npy r NSEED_FIXED LNS_ROUNDS NCAND NH OUT.npy"""
import sys, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, V5
seed, r, NFIX, LNS, NCAND, NH, out = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
Z = np.load(seed); R = np.sqrt(r); rng = np.random.default_rng(23)
Qs = haar(NH, rng); A = np.einsum('kd,ned->nke', V5, Qs)
def cell_of(P): return np.argmax(np.einsum('pd,nkd->pnk', P, A), 2)
def state_E(X, own, CL):
    bad = np.zeros((NH, 5), bool)
    for j, h in enumerate(own):
        if h >= 0:
            s = CL[h] == CL[j]; bad[s, CL[j][s]] = True
    return bad
def feasible(X, C):
    ok = (C ** 2).sum(1) <= r + 1e-12; nX = (X ** 2).sum(1)
    D2 = (C ** 2).sum(1)[:, None] + nX[None] - 2 * C @ X.T
    return ok & np.all(D2 <= 1 + 1e-12, 1)
def grow(X, own, CL, bad, maxsteps=2000):
    for it in range(maxsteps):
        hubs = rng.integers(0, len(X), size=NCAND)
        U = rng.normal(size=(NCAND, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); C1 = X[hubs] + U
        hn = np.linalg.norm(X[hubs], axis=1); hh = X[hubs] / np.maximum(hn, 1e-12)[:, None]
        W = rng.normal(size=(NCAND, 4)); W -= (W * hh).sum(1)[:, None] * hh; W /= np.linalg.norm(W, axis=1, keepdims=True)
        ch = (r + hn ** 2 - 1) / (2 * np.maximum(hn, 1e-12) * R); okc = np.abs(ch) <= 1
        C2 = R * (ch[:, None] * hh + np.sqrt(np.maximum(1 - ch ** 2, 0))[:, None] * W)
        C = np.vstack([C1, C2[okc]]); H = np.r_[hubs, hubs[okc]]
        f = feasible(X, C); C = C[f]; H = H[f]
        if len(C) == 0: break
        CC = cell_of(C); same = CC == CL[H]
        gain = np.array([np.sum(~bad[same[i], CC[i][same[i]]]) for i in range(len(C))])
        b = int(np.argmax(gain))
        if gain[b] <= 0: break
        X = np.vstack([X, C[b]]); own = np.r_[own, H[b]]; CL = np.vstack([CL, CC[b]])
        s = same[b]; bad[s, CC[b][s]] = True
    return X, own, CL, bad
def unique_contrib(X, own, CL):
    cover = np.zeros((NH, 5), int); per = {}
    for j, h in enumerate(own):
        if h >= 0:
            s = CL[h] == CL[j]; m = np.zeros((NH, 5), bool); m[s, CL[j][s]] = True; per[j] = m; cover += m
    contrib = np.zeros(len(X))
    for j, m in per.items():
        u = (m & (cover == 1)).sum(); contrib[j] += u; contrib[own[j]] += u
    return contrib
X = Z[:, :4].copy(); own = Z[:, 4].astype(int).copy(); CL = cell_of(X); bad = state_E(X, own, CL)
t0 = time.time()
X, own, CL, bad = grow(X, own, CL, bad)
best = (bad.sum() / NH, X.copy(), own.copy()); print('initial growth: points %d, train E %.4f, %.0f s' % (len(X), best[0], time.time() - t0), flush=True)
for lr in range(LNS):
    X, own = best[1].copy(), best[2].copy(); CL = cell_of(X)
    con = unique_contrib(X, own, CL); idx = np.arange(NFIX, len(X))
    if len(idx) == 0: break
    drop = set(idx[np.argsort(con[idx])[: max(1, len(idx) // 4)]].tolist())
    changed = True
    while changed:
        changed = False
        for j in range(NFIX, len(X)):
            if j not in drop and own[j] in drop: drop.add(j); changed = True
    keep = np.array([j for j in range(len(X)) if j not in drop]); remap = -np.ones(len(X), int); remap[keep] = np.arange(len(keep))
    X = X[keep]; own = np.array([remap[o] if o >= 0 else -1 for o in own[keep]]); CL = cell_of(X); bad = state_E(X, own, CL)
    X, own, CL, bad = grow(X, own, CL, bad)
    e = bad.sum() / NH
    if e > best[0]: best = (e, X.copy(), own.copy())
    if lr % 5 == 0: print('LNS %d: points %d, train E %.4f (best %.4f), %.0f s' % (lr, len(X), e, best[0], time.time() - t0), flush=True)
X, own = best[1], best[2]; np.save(out, np.hstack([X, own[:, None].astype(float)]))
rg = np.random.default_rng(12345); E = 0.0; NF = 10000; I = own[own >= 0]; J = np.nonzero(own >= 0)[0]
for s0 in range(0, NF, 1000):
    Q2 = haar(1000, rg); A2 = np.einsum('kd,ned->nke', V5, Q2); CLf = np.argmax(np.einsum('pd,nkd->npk', X, A2), 2); sm = CLf[:, I] == CLf[:, J]
    for k in range(5): E += (sm & (CLf[:, J] == k)).any(1).sum()
D = np.sqrt(np.maximum(((X[:, None] - X[None]) ** 2).sum(-1), 0))
print('final: points %d, best train E %.4f, FRESH E_1 %.4f, max dist %.12f, %.0f s' % (len(X), best[0], E / NF, D.max(), time.time() - t0), flush=True)

