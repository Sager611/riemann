#!/usr/bin/env python3
"""anatomyE.py (agent crux3): anatomy of an exact UB adversary: per exact unit pair, direction angle, radii, single-pair blocking
probability (fraction of Haar rotations putting both points in one closed cell), contacts involved; E1 vs the sum of single-pair
probabilities (overlap).  Usage: anatomyE.py FILE.json [NROT]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
J = json.load(open(sys.argv[1])); NR = int(sys.argv[2]) if len(sys.argv) > 2 else 20000
X = np.array([[float(Fr(c)) for c in p] for p in J['points']]); U = [tuple(u) for u in J['unit_pairs']]; R = np.sqrt(float(Fr(J['R2'])))
rng = np.random.default_rng(1)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H); CL = np.argmax(np.einsum('pd,nkd->pnk', X, DIRS), 2)
rows = []; bad = np.zeros((NR, 5), bool)
for i, j in U:
    same = CL[i] == CL[j]; bad[np.arange(NR)[same], CL[i][same]] = True
    ang = np.degrees(np.arccos(np.clip(X[i] @ X[j] / np.linalg.norm(X[i]) / np.linalg.norm(X[j]), -1, 1)))
    rows.append((same.mean(), ang, np.linalg.norm(X[i]) / R, np.linalg.norm(X[j]) / R, int(i < 4) + int(j < 4)))
A = np.array(rows); E1 = bad.sum(1).mean()
print(json.dumps({'file': sys.argv[1].split('/')[-1], 'pairs': len(U), 'E1': round(float(E1), 4), 'sum_single_p': round(float(A[:, 0].sum()), 4),
                  'angle_quartiles': np.quantile(A[:, 1], [0, .25, .5, .75, 1]).round(2).tolist(),
                  'radius_ratio_min_quartiles': np.quantile(np.minimum(A[:, 2], A[:, 3]), [0, .25, .5, .75, 1]).round(4).tolist(),
                  'p_by_angle_bin': {f'{lo}-{lo+5}': [int(((A[:, 1] >= lo) & (A[:, 1] < lo + 5)).sum()), round(float(A[(A[:, 1] >= lo) & (A[:, 1] < lo + 5), 0].sum()), 4)] for lo in range(105, 135, 5)},
                  'pairs_with_contacts': int((A[:, 4] > 0).sum()), 'p_from_contact_pairs': round(float(A[A[:, 4] > 0, 0].sum()), 4)}), flush=True)
