#!/usr/bin/env python3
"""e1cegar.py (agent crux3): E1-CEGAR for the hybrid rule "first fixed fan of F that splits X, else a Haar central fan".  The union bound is
needed on the REST(F) = sets with a unit pair in one closed cell of EVERY member of F.  Round: K exact rest seeds (famblock.py SLSQP
blocking set for F → famseed.py exact) grown by ub4x (Haar, KEEPFIRST keeps the blocking pairs, LNS); fresh E1 (20,000 Haar rotations);
the rest set with the largest E1 is answered by adding its best central fan to F.  Reports sup E1 on REST(F) per round (numerical).
Usage: e1cegar.py CONF BODY.json ROUNDS K SEED OUTDIR"""
import sys, os, json, subprocess, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import minimize
from scipy.linalg import expm
CONF, BODY, ROUNDS, K, seed, OD = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
os.makedirs(OD, exist_ok=True); PY = sys.executable; rng = np.random.default_rng(seed)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
B = json.load(open(BODY)); P = np.array(B['P'], float)
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True); U_, S_, Vt_ = np.linalg.svd(Ph.T @ T); Ga = U_ @ Vt_
if np.linalg.det(Ga) < 0: U_[:, -1] *= -1; Ga = U_ @ Vt_
t = (Ga @ T.T).T; n = np.array([0, 0, 0, 1.0])
def pole(s): return np.vstack([s * n, np.hstack([np.sqrt(15) / 4 * t, -s / 4 * np.ones((4, 1))])])
F = [pole(1), pole(-1)]
M = np.random.default_rng(12345).normal(size=(20000, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H).astype(np.float32)
def E1(fn):
    J = json.load(open(fn)); P2 = [[Fr(c) for c in p] for p in J['points']]; X = np.array([[float(c) for c in p] for p in P2]); n_ = len(X)
    CL = np.argmax(np.einsum('pd,nkd->pnk', X.astype(np.float32), DIRS), 2).astype(np.int8)
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); I, Jj = np.nonzero(np.triu(D > 0.999999, 1))
    I2 = [(i, j) for i, j in zip(I, Jj) if sum((a - b) ** 2 for a, b in zip(P2[i], P2[j])) == 1]
    bad = np.zeros((20000, 5), bool)
    for i, j in I2:
        same = CL[i] == CL[j]; bad[np.flatnonzero(same), CL[i][same]] = True
    return float(bad.sum(1).mean()), X
def best_fan(X, nrot=4000):
    D2 = ((X[:, None] - X[None]) ** 2).sum(-1)
    def val(V):
        cl = np.argmax(X @ V.T, 1); same = cl[:, None] == cl[None]; return float(np.sqrt((D2 * same).max()))
    Mx = rng.normal(size=(nrot, 4, 4)); Q2, R2_ = np.linalg.qr(Mx); H2 = Q2 * np.sign(np.diagonal(R2_, axis1=1, axis2=2))[:, None, :]
    vals = np.array([val(V5 @ h.T) for h in H2]); i0 = int(np.argmin(vals)); iu = np.triu_indices(4, 1)
    def f(w):
        A = np.zeros((4, 4)); A[iu] = w; return val(V5 @ (expm(A - A.T) @ H2[i0]).T)
    res = minimize(f, np.zeros(6), method='Nelder-Mead', options={'maxiter': 800, 'xatol': 1e-6, 'fatol': 1e-7})
    A = np.zeros((4, 4)); A[iu] = res.x; Vb = V5 @ (expm(A - A.T) @ H2[i0]).T; return Vb, val(Vb)
log = []
for rd in range(ROUNDS):
    fam = os.path.join(OD, 'F%d.json' % rd); json.dump({'family': [V.tolist() for V in F]}, open(fam, 'w'))
    procs = []
    for k in range(K):
        tag = os.path.join(OD, 'r%d_k%d' % (rd, k))
        cmd = ('FAMILY_JSON=%s %s Borsuk/agents/crux3/famblock.py %s 1 150 %d %s_blk.json > %s_blk.txt 2>&1 && '
               '%s Borsuk/agents/crux3/famseed.py %s %s_blk.json 0 %s_seed.json > %s_seed.txt 2>&1 && '
               'N=$(python3 -c "import json; print(len(json.load(open(\'%s_seed.json\'))[\'points\']))") && '
               'START=%s_seed.json KEEPFIRST=$N LNS=8 TRIALS=30 MAXSTALL=3 %s Borsuk/agents/crux3/ub4x.py %s 6000 400 %d %s_grow.json > %s_grow.txt 2>&1') % (
               fam, PY, BODY, 1000 * seed + 10 * rd + k, tag, tag, PY, CONF, tag, tag, tag, tag, tag, PY, CONF, 7000 + 10 * rd + k, tag, tag)
        procs.append((tag, subprocess.Popen(cmd, shell=True)))
    res = []
    for tag, p in procs:
        p.wait()
        if os.path.exists(tag + '_grow.json'):
            e, X = E1(tag + '_grow.json'); res.append((e, tag, X))
    if not res: log.append({'round': rd, 'family': len(F), 'verdict': 'no rest seeds (no blocking set found)'}); print(json.dumps(log[-1]), flush=True); break
    res.sort(key=lambda z: -z[0]); e, tag, X = res[0]
    V, v = best_fan(X); F.append(V)
    log.append({'round': rd, 'family': len(F) - 1, 'rest_E1_max': round(e, 4), 'rest_E1_all': [round(z[0], 4) for z in res], 'best_fan_for_worst': round(v, 4), 'worst': tag})
    print(json.dumps(log[-1]), flush=True); json.dump({'log': log, 'family': [V.tolist() for V in F]}, open(os.path.join(OD, 'log.json'), 'w'))
