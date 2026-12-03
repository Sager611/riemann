#!/usr/bin/env python3
"""Structure of an RV-extremal configuration: inner-product histogram, near-graph cliques, tight pairs. Usage: gk_struct.py U.npy t"""
import sys, numpy as np, itertools, collections
U = np.load(sys.argv[1]); t = float(sys.argv[2]); n, d = U.shape; U = U / np.linalg.norm(U, axis=1)[:, None]
G = U @ U.T; iu, ju = np.triu_indices(n, 1); ip = G[iu, ju]
print('n', n, 'd', d, 'rank', np.linalg.matrix_rank(U, 1e-7), 'max ip', ip.max().round(4))
tight = np.abs(ip + t) < 1e-6; print('tight pairs (ip = -t):', int(tight.sum()), ' far (< -t-1e-6):', int((ip < -t - 1e-6).sum()), ' near:', int((ip > -t + 1e-6).sum()))
near = (G > -t + 1e-6); np.fill_diagonal(near, False)
deg = near.sum(1); print('near-degrees', sorted(deg.tolist()))
tri = [q for q in itertools.combinations(range(n), 3) if near[q[0], q[1]] and near[q[0], q[2]] and near[q[1], q[2]]]
print('near triangles', len(tri))
cnt = collections.Counter(np.round(ip, 3)); print('most common ips', cnt.most_common(8))
s = np.linalg.svd(U, compute_uv=False); print('singular values', s.round(4))
print('|sum a_u|', np.linalg.norm(U.sum(0)).round(4))
