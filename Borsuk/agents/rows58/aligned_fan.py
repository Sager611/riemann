#!/usr/bin/env python3
"""rows58: aligned 6-fan at the n = 5 endpoint: regular 5-simplex v_i = (2/sqrt5 a_i, c/sqrt5) (i = 0,1,2; a_i = contact directions
rotated by PHI degrees in W), u_j = (0, d_j) (j = 0,1,2; d_j in Pi, <d_j, c> = -1/sqrt5, <d_j, d_k> = -1/5); apex 0.
Random Pi-rotation g in SO(3) (Haar). E_T = expected number of cells containing a pair at distance >= T.  Numerical.
Usage: aligned_fan.py X.npy ROT SEED PHI T1 [T2 ...]"""
import sys, json, numpy as np
X = np.load(sys.argv[1]); NR = int(sys.argv[2]); seed = int(sys.argv[3]); PHI = float(sys.argv[4]); Ts = [float(a) for a in sys.argv[5:]]
rng = np.random.default_rng(seed); n, D = X.shape; assert D == 5
P = X[:3, :2] / np.linalg.norm(X[:3, :2], axis=1, keepdims=True)
c_ = np.radians(PHI); Rw = np.array([[np.cos(c_), -np.sin(c_)], [np.sin(c_), np.cos(c_)]])
A = P @ Rw.T
c = np.array([0, 0, 1.0])
# d_j: <d_j, c> = -1/sqrt5, unit, mutual -1/5: d_j = -c/sqrt5 + s * f_j, s = sqrt(1 - 1/5), f_j unit in c-perp at 120 deg: <d_j,d_k> = 1/5 + s^2 (-1/2) = 1/5 - 2/5 = -1/5 ok
s = np.sqrt(4 / 5); F = np.array([[np.cos(t), np.sin(t), 0] for t in np.radians([0, 120, 240])])
Dd = -c / np.sqrt(5) + s * F
Vt = np.zeros((6, 5)); Vt[:3, :2] = 2 / np.sqrt(5) * A; Vt[:3, 2:] = c / np.sqrt(5); Vt[3:, 2:] = Dd
G = Vt @ Vt.T; assert np.allclose(np.diag(G), 1) and np.allclose(G[~np.eye(6, dtype=bool)], -0.2), G
n2 = (X * X).sum(1); Dm = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * X @ X.T, 0)); iu = np.triu_indices(n, 1)
pairs = {T: (iu[0][Dm[iu] >= T - 1e-12], iu[1][Dm[iu] >= T - 1e-12]) for T in Ts}
cnt = {T: 0 for T in Ts}; good = {T: 0 for T in Ts}
for it in range(NR):
    Q, R_ = np.linalg.qr(rng.normal(size=(3, 3))); Q = Q * np.sign(np.diag(R_))
    if np.linalg.det(Q) < 0: Q[:, 0] *= -1
    V = Vt.copy(); V[:, 2:] = Vt[:, 2:] @ Q.T
    lab = np.argmax(X @ V.T, axis=1)
    for T in Ts:
        a, b = pairs[T]; same = lab[a] == lab[b]; nb = len(np.unique(lab[a][same]))
        cnt[T] += nb; good[T] += (nb == 0)
print(json.dumps({'file': sys.argv[1].split('/')[-1], 'PHI': PHI, 'rotations': NR, 'E_T': {str(T): round(cnt[T] / NR, 4) for T in Ts},
                  'P_good': {str(T): round(good[T] / NR, 4) for T in Ts}}))
