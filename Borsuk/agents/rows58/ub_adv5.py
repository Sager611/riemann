#!/usr/bin/env python3
"""rows58: greedy E_T-maximising adversary for Haar central fans at the n-dim three-contact endpoint (numerical).
X starts as contacts (+ optional star sample); M fixed Haar rotations; repeatedly add the admissible candidate point that makes
the most (rotation, cell) pairs bad (cell containing a pair at distance >= T); report fresh-sample E_T and P(good).
Usage: ub_adv5.py T M STEPS SEED OUT [seed: tri|star] [C]"""
import sys, json, itertools, numpy as np
T, M, STEPS, seed, out = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
SEEDSET = sys.argv[6] if len(sys.argv) > 6 else 'star'; C = int(sys.argv[7]) if len(sys.argv) > 7 else 1500
D = 5; N1 = D + 1; rng = np.random.default_rng(seed); r = 1 / 3; R = np.sqrt(r)
P = np.zeros((3, D))
for i, a in enumerate((90.0, 210.0, 330.0)): P[i, 0], P[i, 1] = R * np.cos(np.radians(a)), R * np.sin(np.radians(a))
X = P.copy()
if SEEDSET == 'star':
    gr = (1 + 5 ** 0.5) / 2; V6 = []
    for sg in itertools.product([-1, 1], repeat=4): V6.append(np.array(sg) * 0.5)
    for i in range(4):
        for sg in (-1, 1): e = np.zeros(4); e[i] = sg; V6.append(e)
    base = np.array([gr, 1, 1 / gr]) / 2
    evp = [p for p in itertools.permutations(range(4)) if sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2 == 0]
    for p in evp:
        for sg in itertools.product([-1, 1], repeat=3):
            v = np.zeros(4); vals = base * np.array(sg); v[p[0]], v[p[1]], v[p[2]], v[p[3]] = vals[0], vals[1], vals[2], 0; V6.append(v)
    V6 = np.unique(np.round(np.array(V6), 12), axis=0)
    eh = (P[1] - P[2]); eh /= np.linalg.norm(eh); Bm = np.zeros((4, D)); Bm[0] = eh; Bm[1, 2] = Bm[2, 3] = Bm[3, 4] = 1
    S0 = -P[0] / 2 + (V6 @ Bm) / 2
    keep = (np.linalg.norm(S0 - P[1], axis=1) > 1e-9) & (np.linalg.norm(S0 - P[2], axis=1) > 1e-9)
    X = np.vstack([X, S0[keep]])
E6 = np.eye(N1) - 1.0 / N1; U, s, Vt = np.linalg.svd(E6); V = U[:, :D] * s[:D]; V /= np.linalg.norm(V, axis=1, keepdims=True)
def rots(m):
    out = []
    for _ in range(m):
        Q, R_ = np.linalg.qr(rng.normal(size=(D, D))); out.append((V @ (Q * np.sign(np.diag(R_))).T))
    return np.array(out)                       # (m, 6, D)
Rt = rots(M)
def labels(Y, RR): return np.argmax(np.einsum('nd,mkd->mnk', Y, RR), axis=2)     # (m, n)
def bad_cells(Y, RR):
    L = labels(Y, RR); n = len(Y)
    D2 = np.maximum((Y * Y).sum(1)[:, None] + (Y * Y).sum(1)[None] - 2 * Y @ Y.T, 0)
    far = np.sqrt(D2) >= T - 1e-12; iu = np.triu_indices(n, 1); a, b = iu[0][far[iu]], iu[1][far[iu]]
    B = np.zeros((len(RR), N1), bool)
    same = L[:, a] == L[:, b]
    for g in range(len(RR)):
        B[g, np.unique(L[g, a[same[g]]])] = True
    return B
def evaluate(Y, m=3000):
    RR = rots(m); B = bad_cells(Y, RR); return float(B.sum(1).mean()), float((B.sum(1) == 0).mean())
B = bad_cells(X, Rt); e0 = evaluate(X)
log = open(out + '.jsonl', 'w'); print(json.dumps({'start_N': len(X), 'train_E': float(B.sum(1).mean()), 'fresh_E,P_good': e0}), flush=True)
for step in range(STEPS):
    u = rng.normal(size=(C, D)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    cand = np.vstack([R * u, X[rng.integers(0, len(X), C)] + rng.normal(size=(C, D)) * rng.uniform(0.01, 0.2, (C, 1))])
    nc = np.linalg.norm(cand, axis=1); cand *= np.minimum(1, R / nc)[:, None]
    D2 = np.maximum((cand * cand).sum(1)[:, None] + (X * X).sum(1)[None] - 2 * cand @ X.T, 0)
    adm = D2.max(1) <= 1 + 1e-12; cand = cand[adm]; D2 = D2[adm]
    if len(cand) == 0: continue
    F = np.sqrt(D2) >= T - 1e-12                  # (c, n)
    LX = labels(X, Rt); LC = labels(cand, Rt)     # (M, n), (M, c)
    gain = np.zeros(len(cand))
    for g in range(M):
        # candidate c makes cell LC[g,c] bad if it is not bad yet and has a far partner in that cell
        cellmatch = (LC[g][:, None] == LX[g][None, :]) & F
        newbad = cellmatch.any(1) & ~B[g, LC[g]]
        gain += newbad
    best = int(np.argmax(gain))
    if gain[best] <= 0: break
    X = np.vstack([X, cand[best]]); B = bad_cells(X, Rt)
    if (step + 1) % 20 == 0:
        fe = evaluate(X); rec = {'step': step + 1, 'N': len(X), 'train_E': round(float(B.sum(1).mean()), 4), 'fresh_E': round(fe[0], 4), 'fresh_P_good': round(fe[1], 4)}
        log.write(json.dumps(rec) + '\n'); log.flush(); print(json.dumps(rec), flush=True)
np.save(out + '_X.npy', X)
fe = evaluate(X, 5000); print(json.dumps({'final_N': len(X), 'fresh_E': fe[0], 'fresh_P_good': fe[1], 'T': T}), flush=True)
