#!/usr/bin/env python3
"""starbound.py (agent crux3): X-free bound for STAR pairs: F_k = P_Q(the cell containing contact q_k contains a point z of Ω with
|z − q_k| = 1).  The unit sphere S(q_k,1) ∩ Ω is sampled densely (sphere part and interior part).  Sum_k F_k bounds the star-pair part
of E1 for every admissible X at this configuration (numerical estimate).  Usage: starbound.py INST NS NROT SEED"""
import sys, json, numpy as np
inst = json.load(open(sys.argv[1])); NS, NROT, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(seed)
r = inst['r']; R2 = r; P = np.array(inst['centers'] if 'centers' in inst else inst['P'], float)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H)
out = {'inst': sys.argv[1].split('/')[-1], 'r': r}; tot = 0
for k, q in enumerate(P):
    U = rng.normal(size=(NS * 20, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); Z = q + U
    ok = (Z * Z).sum(1) <= R2
    for j, p in enumerate(P):
        if j != k: ok &= ((Z - p) ** 2).sum(1) <= 1
    Z = Z[ok][:NS]; cq = np.argmax(DIRS @ q, 1); CZ = np.argmax(np.einsum('zd,nkd->nzk', Z, DIRS), 2)
    Fk = float((CZ == cq[:, None]).any(1).mean()); out['F%d' % k] = round(Fk, 4); out['nstar%d' % k] = len(Z); tot += Fk
out['sum_F'] = round(tot, 4); print(json.dumps(out), flush=True)
