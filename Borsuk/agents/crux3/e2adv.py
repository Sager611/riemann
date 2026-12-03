#!/usr/bin/env python3
"""e2adv.py (agent crux3): adversary search MAXIMISING E2 = E[C(N,2)] (N = # cells holding a pair at distance >= T) — tests the
second-order target P3 of ROUTE.md §8.  Greedy additions (pool near the sphere + anchor shells; all distances <= 1, |z|^2 <= R2) scored
by the increase of sum_q C(N_q, 2); LNS rounds.  Reports E1 and E2 of the best set (search sample).
Usage: e2adv.py START R2|auto NC T NROT ROUNDS STEPS SEED OUT.json   (env SCRATCH=1, NCAND)"""
import sys, os, json, math, numpy as np
from fractions import Fraction as Fr
a = sys.argv; START, NC, T, NROT, ROUNDS, STEPS, seed, OUT = a[1], int(a[3]), float(a[4]), int(a[5]), int(a[6]), int(a[7]), int(a[8]), a[9]
NCAND = int(os.environ.get('NCAND', '300')); rng = np.random.default_rng(seed)
J = json.load(open(START))
if 'points_float' in J: F = np.array(J['points_float'])
elif 'SCALE' in J: S = Fr(J['SCALE']); F = np.array([[float(Fr(c)) for c in p] for p in J.get('contacts', [])] + [[float(Fr(c) / S) for c in p] for p in J['points']])
else:
    F = np.array([[float(Fr(c)) for c in p] for p in J['points']]); F = F / 3e16 if np.abs(F).max() > 10 else F
R2 = float((F[:NC] ** 2).sum(1).max()) if a[2] == 'auto' else float(Fr(a[2])); R = math.sqrt(R2)
if os.environ.get('SCRATCH'): F = F[:NC]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = np.random.default_rng(4242).normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H)
def cells(Y): return np.argmax(np.einsum('cd,nkd->cnk', Y, DIRS), 2).astype(np.int8)
def masks(F, C):
    D = np.sqrt(((F[:, None] - F[None]) ** 2).sum(-1)); I, J2 = np.nonzero(np.triu(D >= T, 1)); m = np.zeros((NROT, 5), bool)
    for s in range(0, len(I), 4000):
        same = C[I[s:s + 4000]] == C[J2[s:s + 4000]]; cl = C[I[s:s + 4000]]
        for k in range(5): m[:, k] |= np.any(same & (cl == k), 0)
    return m
def e2(m): N = m.sum(1); return float((N * (N - 1) / 2).mean()), float(N.mean())
def grow(F, steps):
    C = cells(F); m = masks(F, C)
    W = rng.normal(size=(30000, 4)); W /= np.linalg.norm(W, axis=1, keepdims=True); pool = W * R * (1 - 1e-9) * rng.uniform(0, 1, 30000)[:, None] ** 0.125
    pool = pool[np.sqrt(((pool[:, None] - F[None]) ** 2).sum(-1)).max(1) <= 1 - 1e-12]
    for st in range(steps):
        Z = pool[rng.choice(len(pool), min(len(pool), NCAND // 2), replace=False)] if len(pool) else np.zeros((0, 4))
        A = F[rng.integers(len(F), size=3000)]; U = rng.normal(size=(3000, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        S2 = A + U * rng.uniform(T, 1.0, 3000)[:, None]; S2 = S2[(S2 * S2).sum(1) <= R2 * (1 - 1e-12)]
        if len(S2): S2 = S2[np.sqrt(((S2[:, None] - F[None]) ** 2).sum(-1)).max(1) <= 1 - 1e-12][:NCAND // 2]
        Z = np.vstack([Z, S2]) if len(S2) else Z
        if len(Z) == 0: break
        CZ = cells(Z); DZ = np.sqrt(((Z[:, None] - F[None]) ** 2).sum(-1)); N0 = m.sum(1); base = (N0 * (N0 - 1) / 2).sum()
        best, bi, bm = 0.0, -1, None
        for i in range(len(Z)):
            P = np.flatnonzero(DZ[i] >= T)
            if len(P) == 0: continue
            hit = np.any(C[P] == CZ[i][None], 0)                  # rotations where z joins a far partner in its cell
            m2 = m.copy(); m2[np.arange(NROT), CZ[i]] |= hit; N = m2.sum(1); val = (N * (N - 1) / 2).sum() - base
            if val > best: best, bi, bm = val, i, m2
        if bi < 0: continue
        F = np.vstack([F, Z[bi]]); C = np.vstack([C, CZ[bi:bi + 1]]); m = bm
        pool = pool[np.sqrt(((pool - Z[bi]) ** 2).sum(1)) <= 1 - 1e-12]
    return F, m
F, m = grow(F, STEPS); best = (e2(m)[0], F.copy(), e2(m)[1])
print(json.dumps({'round': 0, 'n': len(F), 'E2': round(best[0], 4), 'E1': round(best[2], 4)}), flush=True)
for rd in range(1, ROUNDS + 1):
    Fb = best[1]; keep = np.r_[np.arange(NC), NC + np.flatnonzero(rng.uniform(size=len(Fb) - NC) > rng.uniform(0.2, 0.6))]
    F2, m2 = grow(Fb[keep], STEPS); v, e1 = e2(m2)
    if v > best[0]: best = (v, F2.copy(), e1)
    print(json.dumps({'round': rd, 'n': len(F2), 'E2': round(v, 4), 'E1': round(e1, 4), 'best_E2': round(best[0], 4)}), flush=True)
    json.dump({'R2': R2, 'T': T, 'NC': NC, 'points_float': best[1].tolist()}, open(OUT, 'w'))
print(json.dumps({'final_best_E2_search': round(best[0], 4), 'E1_of_best': round(best[2], 4), 'n': len(best[1])}), flush=True)
