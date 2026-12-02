#!/usr/bin/env python3
"""densify.py (agent crux3): does E1 of an exact UB adversary grow when its unit-pair stars are made dense (toward the compact closure)?
For every point x with unit partners, sample new partners z = x + u (u a unit vector near an existing partner direction), keep z if
|z| <= R(1 - 1e-12) and |z - y| <= 1 - 1e-9 for all current points y != x; add up to NADD points; E1 on 20,000 fresh rotations
(unit pairs: |d - 1| <= 1e-9).  Floats (numerical).  Usage: densify.py FILE.json NADD SPREAD SEED"""
import sys, json, numpy as np
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); NADD, SPREAD, seed = int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(seed)
X = np.array([[float(Fr(c)) for c in p] for p in J['points']]); R2 = float(Fr(J['R2'])); U = [tuple(u) for u in J['unit_pairs']]
partners = {}
for i, j in U: partners.setdefault(i, []).append(j); partners.setdefault(j, []).append(i)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
NH = 20000; M = np.random.default_rng(12345).normal(size=(NH, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H).astype(np.float32)
def E1(X):
    n = len(X); CL = np.argmax(np.einsum('pd,nkd->pnk', X.astype(np.float32), DIRS), 2).astype(np.int8)
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1)); I, Jj = np.nonzero(np.triu(np.abs(D - 1) <= 1e-9, 1))
    bad = np.zeros((NH, 5), bool)
    for s in range(0, len(I), 2000):
        same = CL[I[s:s + 2000]] == CL[Jj[s:s + 2000]]
        for k in range(5): bad[:, k] |= np.any(same & (CL[I[s:s + 2000]] == k), 0)
    return float(bad.sum(1).mean()), len(I)
e0 = E1(X); out = {'file': sys.argv[1].split('/')[-1], 'n0': len(X), 'E1_0': round(e0[0], 4), 'pairs0': e0[1]}
centres = [i for i in partners]; added = 0; tries = 0
while added < NADD and tries < 200 * NADD:
    tries += 1; i = centres[rng.integers(len(centres))]; j = partners[i][rng.integers(len(partners[i]))]
    u = X[j] - X[i]; u = u / np.linalg.norm(u) + SPREAD * rng.normal(size=4); u /= np.linalg.norm(u); z = X[i] + u
    if z @ z > R2 * (1 - 1e-12): continue
    d = np.sqrt(((X - z) ** 2).sum(1)); d[i] = 0
    if d.max() > 1 - 1e-9: continue
    X = np.vstack([X, z]); partners[i].append(len(X) - 1); partners[len(X) - 1] = [i]; added += 1
    if added in (NADD // 4, NADD // 2, NADD):
        e = E1(X); out['E1_after_%d' % added] = round(e[0], 4); out['pairs_after_%d' % added] = e[1]
out['added'] = added; out['tries'] = tries
print(json.dumps(out), flush=True)
