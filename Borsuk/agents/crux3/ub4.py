#!/usr/bin/env python3
"""ub4.py (agent crux3): set-dependent, symmetry-breaking rule for Open4 — CENTRAL SIMPLEX FANS with a set-dependent rotation
(rule CF0_4: cells C_k(Q) = {x : <x - o, Q v_k> >= <x - o, Q v_j> for all j}, o = circumcentre, v_k a regular simplex, Q in O(4)
chosen per set) — and its proof route UB_4(T): E_Q[#cells containing a pair of X at distance >= T] < 1 for every admissible X
(open3b's Lemma UB for the type-3 crux, here for any Open4 configuration).  Measures on a fixed Haar sample of NROT rotations:
P_good(X, T) (fraction of rotations with no bad cell) and E(X, T) (mean number of bad cells).
Adversary (greedy, admissible): repeatedly add the admissible body point that blocks the most currently-good sampled rotations
(candidates: random alive pool points + targeted points); stops when every sampled rotation is blocked (CF0_4 refuted on the sample:
then re-check with a fresh 100,000-rotation sample) or after STEPS.  Usage: ub4.py BODY_INST.json T NROT STEPS SEED OUTPREFIX [START.npy]"""
import sys, json, time, os, numpy as np
inst = json.load(open(sys.argv[1])); T, NROT, STEPS, seed, OUT = float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rng = np.random.default_rng(seed); t0 = time.time()
P = np.array(inst['centers'] if 'centers' in inst else inst['P'], float); r = float(inst['r']); R = np.sqrt(r)
cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
def haar(n):
    M = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, haar(NROT)).astype(np.float32)          # (NROT, 5, 4)
if os.environ.get('ALIGN'):            # contact-aligned rotation measure: 4 contacts near 4 cell centres, perturbation angle <= ALIGN deg
    from itertools import permutations
    from scipy.linalg import expm
    alpha = np.radians(float(os.environ['ALIGN'])); Ph = P / np.linalg.norm(P, axis=1, keepdims=True); bestQ, bestc = None, 1e9
    for omit in range(5):
        idx = [k for k in range(5) if k != omit]
        for perm in permutations(idx):
            A = V5[list(perm)]; U_, _, Vt_ = np.linalg.svd(Ph.T @ A); Qc = U_ @ Vt_          # Q A^T ~ Ph^T  (Q v_perm(i) ~ q_i)
            c = np.sum((A @ Qc.T - Ph) ** 2)
            if c < bestc: bestc, bestQ = c, Qc
    iu4 = np.triu_indices(4, 1); Rs_ = []
    for _ in range(NROT):
        w = rng.normal(size=6); w *= alpha * rng.uniform(0, 1) ** (1 / 6) / np.linalg.norm(w)
        S = np.zeros((4, 4)); S[iu4] = w; S = S - S.T; Rs_.append(expm(S) @ bestQ)
    DIRS = np.einsum('kd,ned->nke', V5, np.array(Rs_)).astype(np.float32)
    print(json.dumps({'align_deg': float(os.environ['ALIGN']), 'procrustes_residual': float(bestc)}), flush=True)
def cells(Y): return np.argmax(np.einsum('pd,nkd->pnk', Y.astype(np.float32), DIRS), 2).astype(np.int8)   # (p, NROT)
def inbody(Z, tol=1e-12):
    ok = (Z * Z).sum(1) <= r - tol
    for q in P: ok &= ((Z - q) ** 2).sum(1) <= 1 - tol
    for nv, c in cuts: ok &= Z @ nv <= c - tol
    return ok
# pool: boundary rays (sphere / contact spheres / cuts) + interior shell points
def smax(d):
    s = np.full(len(d), R)
    for q in P:
        dq = d @ q; s = np.minimum(s, dq + np.sqrt(np.maximum(dq * dq + 1 - q @ q, 0)))
    for nv, c in cuts:
        dn = d @ nv; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
    return s
d = rng.normal(size=(60000, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); sm = smax(d)
POOL = np.vstack([d * sm[:, None] * (1 - 1e-9), d[:30000] * (sm[:30000] * rng.uniform(0.85, 1.0, 30000))[:, None]])
POOL = POOL[inbody(POOL)]
import os as _os
if _os.environ.get('SPHERE_POOL', '0') == '1':       # candidates only on the circumsphere (smallest angle per distance: most blocking)
    d = rng.normal(size=(400000, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); S = d * R * (1 - 1e-9)
    POOL = S[inbody(S, tol=0)][:90000]
X = np.load(sys.argv[7])[:, :4] if len(sys.argv) > 7 else P.copy()
alive = np.ones(len(POOL), bool)
for x in X: alive &= ((POOL - x) ** 2).sum(1) <= 1 - 1e-12
CX = cells(X)
def measures(X, CX):
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1))
    badcell = np.zeros((NROT, 5), bool)
    for s in range(0, len(I), 4000):
        same = CX[I[s:s + 4000]] == CX[J[s:s + 4000]]                       # (pairs, NROT)
        for k in range(5): badcell[:, k] |= np.any(same & (CX[I[s:s + 4000]] == k), 0)
    return badcell
BC = measures(X, CX); log = []
def report(step):
    good = ~BC.any(1); e = BC.sum(1).mean()
    rec = {'step': step, 'n': len(X), 'P_good': float(good.mean()), 'E_badcells': float(e), 'alive_pool': int(alive.sum()), 'sec': round(time.time() - t0)}
    print(json.dumps(rec), flush=True); return rec
rec = report(0)
for step in range(1, STEPS + 1):
    good = ~BC.any(1)
    if not good.any(): print(json.dumps({'event': 'all sampled rotations blocked', 'n': len(X)}), flush=True); break
    A = np.flatnonzero(alive)
    if len(A) == 0: print(json.dumps({'event': 'pool exhausted'}), flush=True); break
    import os
    NC = int(os.environ.get('NCAND', '1500')); NT = int(os.environ.get('NTARG', '25'))
    cand = list(A[rng.choice(len(A), min(NC, len(A)), replace=False)])
    Gs = np.flatnonzero(~BC.any(1))
    for _ in range(NT):                     # targeted: a good rotation n, a point x; alive pool points in x's n-cell at distance >= T
        nrot = Gs[rng.integers(len(Gs))]; xi = rng.integers(len(X))
        cl = np.argmax(POOL[A] @ DIRS[nrot].T.astype(np.float64), 1)
        m = (cl == CX[xi, nrot]) & (((POOL[A] - X[xi]) ** 2).sum(1) >= T * T)
        if m.any(): cand += list(A[np.flatnonzero(m)[:40]])
    cand = np.unique(np.array(cand))
    Z = POOL[cand]; CZ = cells(Z)                                            # (c, NROT)
    D2z = ((Z[:, None] - X[None]) ** 2).sum(-1)                              # (c, n)
    G = np.flatnonzero(good); best, bscore = None, -1
    for ci in range(len(Z)):
        F = np.flatnonzero(D2z[ci] >= T * T)
        if len(F) == 0: continue
        hit = np.any(CX[F][:, G] == CZ[ci, G][None], 0).sum()               # good rotations this point would block
        if hit > bscore: best, bscore = ci, hit
    if (best is None or bscore <= 0) and len(A) > 1:     # two-point move: a far pair of alive pool points in one cell of a good rotation
        bp, bps = None, 0
        for _ in range(40):
            nrot = G[rng.integers(len(G))]; k = rng.integers(5)
            cl = np.argmax(POOL[A] @ DIRS[nrot].T.astype(np.float64), 1); Ak = A[cl == k]
            if len(Ak) < 2: continue
            z1i = Ak[rng.integers(len(Ak))]; d2 = ((POOL[Ak] - POOL[z1i]) ** 2).sum(1)
            cand2 = Ak[(d2 >= T * T) & (d2 <= 1 - 1e-12)]
            if len(cand2) == 0: continue
            Z2 = POOL[cand2[:200]]; C2 = cells(Z2); c1 = cells(POOL[z1i][None])[0]
            hits = ((C2 == c1[None]) & good[None]).sum(1); j = int(np.argmax(hits))
            if hits[j] > bps: bps, bp = int(hits[j]), (z1i, cand2[j], C2[j], c1)
        if bp is not None:
            z1i, z2i, c2, c1 = bp
            for zi, cz in ((z1i, c1), (z2i, c2)):
                X = np.vstack([X, POOL[zi]]); CX = np.vstack([CX, cz[None]]); alive &= ((POOL - POOL[zi]) ** 2).sum(1) <= 1 - 1e-12
            BC = measures(X, CX); globals()['stalls'] = 0
            if step % 10 == 0: rec = report(step)
            continue
    if best is None or bscore <= 0:
        stalls = globals().get('stalls', 0) + 1; globals()['stalls'] = stalls
        if stalls >= int(os.environ.get('MAXSTALL', '3')): print(json.dumps({'event': 'stall', 'n': len(X)}), flush=True); break
        continue
    globals()['stalls'] = 0
    z = Z[best]; X = np.vstack([X, z]); CX = np.vstack([CX, CZ[best][None]])
    alive &= ((POOL - z) ** 2).sum(1) <= 1 - 1e-12
    BC = measures(X, CX)
    if step % 10 == 0: rec = report(step)
rec = report(step); np.save(OUT + '_X.npy', X); json.dump(rec, open(OUT + '.json', 'w'))
# large-neighbourhood search (env LNS=rounds): drop the 20 % of non-contact points with the least marginal blocking, regrow greedily
best_E, best_X = float(BC.sum(1).mean()), X.copy()
for lns in range(int(os.environ.get('LNS', '0'))):
    nc = len(P); keep = list(range(nc)); contrib = []
    for i in range(nc, len(X)):
        idx = [j for j in range(len(X)) if j != i]; contrib.append((measures(X[idx], CX[idx]).sum(1).mean(), i))
    contrib.sort(reverse=True)                         # removing i leaves E = value: high value = point i contributes little
    drop = set(i for _, i in contrib[:max(1, (len(X) - nc) // 5)])
    idx = [j for j in range(len(X)) if j not in drop]; X, CX = X[idx], CX[idx]
    alive = np.ones(len(POOL), bool)
    for x in X: alive &= ((POOL - x) ** 2).sum(1) <= 1 - 1e-12
    BC = measures(X, CX); globals()['stalls'] = 0
    for step2 in range(1, 400):
        good = ~BC.any(1)
        if not good.any(): break
        A = np.flatnonzero(alive)
        if len(A) == 0: break
        cand = list(A[rng.choice(len(A), min(int(os.environ.get('NCAND', '1500')), len(A)), replace=False)])
        Gs = np.flatnonzero(good)
        for _ in range(int(os.environ.get('NTARG', '25'))):
            nrot = Gs[rng.integers(len(Gs))]; xi = rng.integers(len(X))
            cl = np.argmax(POOL[A] @ DIRS[nrot].T.astype(np.float64), 1)
            mm = (cl == CX[xi, nrot]) & (((POOL[A] - X[xi]) ** 2).sum(1) >= T * T)
            if mm.any(): cand += list(A[np.flatnonzero(mm)[:40]])
        cand = np.unique(np.array(cand)); Z = POOL[cand]; CZ = cells(Z); D2z = ((Z[:, None] - X[None]) ** 2).sum(-1)
        G = np.flatnonzero(good); bi, bs = None, 0
        for ci in range(len(Z)):
            F = np.flatnonzero(D2z[ci] >= T * T)
            if len(F) == 0: continue
            hit = np.any(CX[F][:, G] == CZ[ci, G][None], 0).sum()
            if hit > bs: bi, bs = ci, hit
        if bi is None:
            globals()['stalls'] += 1
            if globals()['stalls'] >= 10: break
            continue
        globals()['stalls'] = 0; z = Z[bi]; X = np.vstack([X, z]); CX = np.vstack([CX, CZ[bi][None]])
        alive &= ((POOL - z) ** 2).sum(1) <= 1 - 1e-12; BC = measures(X, CX)
    e = float(BC.sum(1).mean()); print(json.dumps({'lns_round': lns, 'n': len(X), 'E_badcells': e, 'best_E': max(e, best_E), 'sec': round(time.time() - t0)}), flush=True)
    if e > best_E: best_E, best_X = e, X.copy(); np.save(OUT + '_best_X.npy', best_X)
