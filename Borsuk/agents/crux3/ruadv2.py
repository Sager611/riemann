#!/usr/bin/env python3
"""ruadv.py / ruadv2 mode (agent crux3): falsification search against the RU rule (central fan at the circumcentre + runner-up repair of bad cells,
fanrepair2.py).  Minimises the fraction of NROT sampled rotations for which RU succeeds at threshold T.  Greedy additions (pool points
near the sphere + anchor-shell points; all distances <= 1, |z|^2 <= R2) scored by the number of currently-successful rotations that
fail after adding the candidate; LNS rounds (drop 20-60 % of non-contact points, regrow).  Floats.
Usage: ruadv.py START R2|auto NC T NROT ROUNDS STEPS SEED OUT.json   (env SCRATCH=1: start from the NC contacts only; NCAND)"""
import sys, os, json, math, itertools, numpy as np
from fractions import Fraction as Fr
a = sys.argv; START, NC, T, NROT, ROUNDS, STEPS, seed, OUT = a[1], int(a[3]), float(a[4]), int(a[5]), int(a[6]), int(a[7]), int(a[8]), a[9]
NCAND = int(os.environ.get('NCAND', '40')); rng = np.random.default_rng(seed)
if START.endswith('.npy'): F = np.load(START)[:, :4]
else:
    J = json.load(open(START))
    if 'points_float' in J: F = np.array(J['points_float'])
    elif 'SCALE' in J: S = Fr(J['SCALE']); F = np.array([[float(Fr(c)) for c in p] for p in J.get('contacts', [])] + [[float(Fr(c) / S) for c in p] for p in J['points']])
    else:
        F = np.array([[float(Fr(c)) for c in p] for p in J['points']]); F = F / 3e16 if np.abs(F).max() > 10 else F
R2 = float((F[:NC] ** 2).sum(1).max()) if a[2] == 'auto' else float(Fr(a[2])); R = math.sqrt(R2)
if os.environ.get('SCRATCH'): F = F[:NC]
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = np.random.default_rng(4242).normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H)                       # (NROT, 5, 4)
def c12(Y):
    S = np.einsum('cd,nkd->cnk', Y, DIRS); o = np.argsort(-S, 2); return o[:, :, 0].astype(np.int8), o[:, :, 1].astype(np.int8)
def bip(nodes, edges):
    adj = {v: [] for v in nodes}
    for x, y in edges: adj[x].append(y); adj[y].append(x)
    col = {}
    for s in nodes:
        if s in col: continue
        col[s] = 0; st = [s]
        while st:
            v = st.pop()
            for w in adj[v]:
                if w not in col: col[w] = 1 - col[v]; st.append(w)
                elif col[w] == col[v]: return None
    return col
def ru_frac(c1, c2, I, Jj):
    """fraction of RU options that fail (1.0 = RU fails); 0 if no bad cell"""
    same = c1[I] == c1[Jj]
    if not same.any(): return 0.0
    opts = []
    for k in sorted(set(c1[I[same]].tolist())):
        sel = same & (c1[I] == k); e = list(zip(I[sel].tolist(), Jj[sel].tolist())); nodes = sorted(set(I[sel].tolist()) | set(Jj[sel].tolist()))
        col = bip(nodes, e)
        opts.append([nodes] if col is None else [[v for v in nodes if col[v] == 0], [v for v in nodes if col[v] == 1], nodes])
    if len(opts) > 4: return 1.0
    tot = bad = 0
    for ch in itertools.product(*opts):
        c = c1.copy()
        for mv in ch: c[mv] = c2[mv]
        tot += 1; bad += bool(np.any(c[I] == c[Jj]))
    return bad / tot
def ru_ok(c1, c2, I, Jj):
    same = c1[I] == c1[Jj]
    if not same.any(): return True
    opts = []
    for k in sorted(set(c1[I[same]].tolist())):
        sel = same & (c1[I] == k); e = list(zip(I[sel].tolist(), Jj[sel].tolist())); nodes = sorted(set(I[sel].tolist()) | set(Jj[sel].tolist()))
        col = bip(nodes, e)
        opts.append([nodes] if col is None else [[v for v in nodes if col[v] == 0], [v for v in nodes if col[v] == 1], nodes])
    if len(opts) > 4: return False
    for ch in itertools.product(*opts):
        c = c1.copy()
        for mv in ch: c[mv] = c2[mv]
        if not np.any(c[I] == c[Jj]): return True
    return False
def pairs(F):
    D = np.sqrt(((F[:, None] - F[None]) ** 2).sum(-1)); return np.nonzero(np.triu(D >= T, 1))
def status(F, C1, C2):
    I, Jj = pairs(F); return np.array([ru_ok(C1[:, q], C2[:, q], I, Jj) for q in range(NROT)])
def grow(F, steps):
    C1, C2 = c12(F); ok = status(F, C1, C2)
    W = rng.normal(size=(30000, 4)); W /= np.linalg.norm(W, axis=1, keepdims=True); pool = W * R * (1 - 1e-9) * rng.uniform(0, 1, 30000)[:, None] ** 0.125
    pool = pool[np.sqrt(((pool[:, None] - F[None]) ** 2).sum(-1)).max(1) <= 1 - 1e-12]
    for st in range(steps):
        G = np.flatnonzero(ok)
        if len(G) == 0: break
        Z = pool[rng.choice(len(pool), min(len(pool), NCAND // 2), replace=False)] if len(pool) else np.zeros((0, 4))
        A = F[rng.integers(len(F), size=3000)]; U = rng.normal(size=(3000, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
        S2 = A + U * rng.uniform(T, 1.0, 3000)[:, None]; S2 = S2[(S2 * S2).sum(1) <= R2 * (1 - 1e-12)]
        if len(S2): S2 = S2[np.sqrt(((S2[:, None] - F[None]) ** 2).sum(-1)).max(1) <= 1 - 1e-12][:NCAND // 2]
        Z = np.vstack([Z, S2]) if len(S2) else Z
        I0, J0 = pairs(F)
        # targeted candidates: block a repair option (z in the runner-up cell of a bad-pair endpoint x, |z - x| in [T, 1])
        tg = []
        for _ in range(60):
            q = G[rng.integers(len(G))]; same = C1[I0, q] == C1[J0, q]
            if not same.any(): continue
            e = rng.choice(np.flatnonzero(same)); x = (I0[e], J0[e])[rng.integers(2)]; tc = C2[x, q]
            U2 = rng.normal(size=(200, 4)); U2 /= np.linalg.norm(U2, axis=1, keepdims=True); Zc = F[x] + U2 * rng.uniform(T, 1.0, 200)[:, None]
            Zc = Zc[(Zc * Zc).sum(1) <= R2 * (1 - 1e-12)]
            if len(Zc) == 0: continue
            Zc = Zc[np.argmax(Zc @ DIRS[q].T, 1) == tc]
            if len(Zc) == 0: continue
            Zc = Zc[np.sqrt(((Zc[:, None] - F[None]) ** 2).sum(-1)).max(1) <= 1 - 1e-12]
            if len(Zc): tg.append(Zc[0])
            if len(tg) >= NCAND // 2: break
        if tg: Z = np.vstack([Z, np.array(tg)]) if len(Z) else np.array(tg)
        if len(Z) == 0: break
        fr0 = {q: ru_frac(C1[:, q], C2[:, q], I0, J0) for q in G}
        best, bz = (0, 0.0), None
        for z in Z:
            dz = np.sqrt(((F - z) ** 2).sum(1)); P = np.flatnonzero(dz >= T)
            if len(P) == 0: continue
            I = np.r_[I0, P]; Jj = np.r_[J0, np.full(len(P), len(F))]
            z1, z2 = c12(z[None]); kill = 0
            sec = 0.0
            for q in G:
                c1 = np.r_[C1[:, q], z1[0, q]]; c2 = np.r_[C2[:, q], z2[0, q]]
                f = ru_frac(c1, c2, I, Jj)
                if f >= 1.0: kill += 1
                sec += f - fr0[q]
            if (kill, sec) > best: best, bz = (kill, sec), z
        if bz is None: continue
        F = np.vstack([F, bz]); z1, z2 = c12(bz[None]); C1 = np.vstack([C1, z1]); C2 = np.vstack([C2, z2])
        pool = pool[np.sqrt(((pool - bz) ** 2).sum(1)) <= 1 - 1e-12]
        I, Jj = pairs(F); ok = np.array([ru_ok(C1[:, q], C2[:, q], I, Jj) if ok[q] else False for q in range(NROT)])
    return F, ok
F, ok = grow(F, STEPS); best = (ok.mean(), F.copy())
print(json.dumps({'round': 0, 'n': len(F), 'P_RU': round(float(ok.mean()), 4)}), flush=True)
for rd in range(1, ROUNDS + 1):
    Fb = best[1]; keep = np.r_[np.arange(NC), NC + np.flatnonzero(rng.uniform(size=len(Fb) - NC) > rng.uniform(0.2, 0.6))]
    F2, ok2 = grow(Fb[keep], STEPS)
    if ok2.mean() < best[0]: best = (ok2.mean(), F2.copy())
    print(json.dumps({'round': rd, 'n': len(F2), 'P_RU': round(float(ok2.mean()), 4), 'best': round(float(best[0]), 4)}), flush=True)
    json.dump({'R2': R2, 'T': T, 'NC': NC, 'points_float': best[1].tolist()}, open(OUT, 'w'))
print(json.dumps({'final_best_P_RU_search': round(float(best[0]), 4), 'n': len(best[1])}), flush=True)
