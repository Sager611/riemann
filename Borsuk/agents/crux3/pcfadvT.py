#!/usr/bin/env python3
"""pcfadvT.py (agent crux3): falsification search against PCF_T (some rotation of the central fan has no closed cell holding a pair at
distance >= T).  Objective: minimise P_good(T) = fraction of NROT sampled rotations (fixed seed) that are good.  Moves: greedy additions
(anchor shell |z - p| in [T, 1], or random ball points; all distances <= 1, |z|^2 <= R2) scored by the number of good rotations killed,
plus LNS (drop a random fraction of non-contact points, regrow).  Floats; the start file supplies contacts (first NC points).
Usage: pcfadvT.py START R2 NC T NROT ROUNDS STEPS SEED OUT.json   (START: json points/points_float/SCALE-format or .npy)"""
import sys, json, math, numpy as np
from fractions import Fraction as Fr
import os
a = sys.argv; START, NC, T, NROT, ROUNDS, STEPS, seed, OUT = a[1], int(a[3]), float(a[4]), int(a[5]), int(a[6]), int(a[7]), int(a[8]), a[9]
rng = np.random.default_rng(seed)
if START.endswith('.npy'): F = np.load(START)
else:
    J = json.load(open(START))
    if 'points_float' in J: F = np.array(J['points_float'])
    elif 'SCALE' in J: S = Fr(J['SCALE']); F = np.array([[float(Fr(c)) for c in p] for p in J.get('contacts', [])] + [[float(Fr(c) / S) for c in p] for p in J['points']])
    else: F = np.array([[float(Fr(c)) for c in p] for p in J['points']])
if F.max() > 10: F = F / 3e16
R2 = float((F[:NC] ** 2).sum(1).max()) if a[2] == 'auto' else float(Fr(a[2])); R = math.sqrt(R2)
if os.environ.get('SCRATCH'): F = F[:NC]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = np.random.default_rng(4242).normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H)
def cells(Y): return np.argmax(np.einsum('cd,nkd->cnk', Y, DIRS), 2).astype(np.int8)
def goodmask(F, C):
    D = np.sqrt(((F[:, None] - F[None]) ** 2).sum(-1)); I, J2 = np.nonzero(np.triu(D >= T, 1)); g = np.ones(NROT, bool)
    for s in range(0, len(I), 4000): g &= ~np.any(C[I[s:s + 4000]] == C[J2[s:s + 4000]], 0)
    return g
NPOOL = 40000
def grow(F, steps):
    C = cells(F); g = goodmask(F, C)
    W = rng.normal(size=(NPOOL, 4)); W /= np.linalg.norm(W, axis=1, keepdims=True); pool = W * R * (1 - 1e-9) * rng.uniform(0, 1, NPOOL)[:, None] ** 0.125
    pool = pool[np.sqrt(((pool[:, None] - F[None]) ** 2).sum(-1)).max(1) <= 1 - 1e-12]
    for st in range(steps):
        G = np.flatnonzero(g)
        if len(G) == 0 or len(pool) == 0: break
        Z = pool[rng.choice(len(pool), min(len(pool), 200), replace=False)]
        A = F[rng.integers(len(F), size=4000)]; U = rng.normal(size=(4000, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        S2 = A + U * rng.uniform(T, 1.0, 4000)[:, None]; S2 = S2[(S2 * S2).sum(1) <= R2 * (1 - 1e-12)]
        if len(S2): S2 = S2[np.sqrt(((S2[:, None] - F[None]) ** 2).sum(-1)).max(1) <= 1 - 1e-12][:200]
        Z = np.vstack([Z, S2]) if len(S2) else Z
        if len(Z) == 0: break
        DZ = np.sqrt(((Z[:, None] - F[None]) ** 2).sum(-1))
        CZ = cells(Z); best, bi = 0, -1
        for i in range(len(Z)):
            P = np.flatnonzero(DZ[i] >= T)
            if len(P) == 0: continue
            k = np.any(C[P][:, G] == CZ[i, G][None], 0).sum()
            if k > best: best, bi = k, i
        if bi < 0: continue
        F = np.vstack([F, Z[bi]]); C = np.vstack([C, CZ[bi:bi + 1]]); P = np.flatnonzero(DZ[bi] >= T)
        g &= ~np.any(C[P] == CZ[bi][None], 0)
        pool = pool[np.sqrt(((pool - Z[bi]) ** 2).sum(1)) <= 1 - 1e-12]
    return F, g
F, g = grow(F, STEPS); best = (g.mean(), F.copy())
print(json.dumps({'round': 0, 'n': len(F), 'P_good': round(float(g.mean()), 4)}), flush=True)
for rd in range(1, ROUNDS + 1):
    Fb = best[1]; keep = np.r_[np.arange(NC), NC + np.flatnonzero(rng.uniform(size=len(Fb) - NC) > rng.uniform(0.2, 0.6))]
    F2, g2 = grow(Fb[keep], STEPS)
    if g2.mean() < best[0]: best = (g2.mean(), F2.copy())
    print(json.dumps({'round': rd, 'n': len(F2), 'P_good': round(float(g2.mean()), 4), 'best': round(float(best[0]), 4)}), flush=True)
json.dump({'R2': a[2], 'T': T, 'NC': NC, 'points_float': best[1].tolist()}, open(OUT, 'w'))
print(json.dumps({'final_best_P_good_search': round(float(best[0]), 4), 'n': len(best[1])}), flush=True)
