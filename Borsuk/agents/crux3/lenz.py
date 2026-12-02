#!/usr/bin/env python3
"""lenz.py (agent crux3): Lenz-type adversary for UB(1): two arcs on circles of radii rho1, rho2 (rho1^2 + rho2^2 = 1) in orthogonal
planes through a common centre c, cut to the ball B(0,R); every cross pair is at distance exactly 1 (complete bipartite unit graph).
E1 = E_Q #{cells meeting both arcs} (cells closed; numerical).  Scans c = -alpha (e1 + e3)/sqrt2 and rho1.  Usage: lenz.py R2 NROT"""
import sys, json, numpy as np
R2, NROT = float(sys.argv[1]), int(sys.argv[2]); R = np.sqrt(R2); rng = np.random.default_rng(5)
s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))]); V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); H = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, H)
e = np.eye(4); best = []
for alpha in np.linspace(0.30, 0.75, 10):
    for rho1 in np.linspace(0.45, 0.89, 9):
        rho2 = np.sqrt(1 - rho1 ** 2)
        for tilt in np.linspace(0, np.pi / 2, 4):
            u = (np.cos(tilt) * e[0] + np.sin(tilt) * e[2]); w = (-np.sin(tilt) * e[0] + np.cos(tilt) * e[2])
            c = -alpha * (e[0] + e[2]) / np.sqrt(2)
            t = np.linspace(-np.pi, np.pi, 721)
            A = c + rho1 * (np.cos(t)[:, None] * u + np.sin(t)[:, None] * e[1]); B = c + rho2 * (np.cos(t)[:, None] * w + np.sin(t)[:, None] * e[3])
            A = A[(A ** 2).sum(1) <= R2]; B = B[(B ** 2).sum(1) <= R2]
            if len(A) < 2 or len(B) < 2: continue
            dA = np.sqrt(((A[:, None] - A[None]) ** 2).sum(-1)).max(); dB = np.sqrt(((B[:, None] - B[None]) ** 2).sum(-1)).max()
            if dA > 1 or dB > 1: continue
            CA = np.argmax(np.einsum('pd,nkd->npk', A, DIRS), 2); CB = np.argmax(np.einsum('pd,nkd->npk', B, DIRS), 2)
            mA = np.zeros((NROT, 5), bool); mB = np.zeros((NROT, 5), bool)
            for k in range(5): mA[:, k] = (CA == k).any(1); mB[:, k] = (CB == k).any(1)
            E1 = (mA & mB).sum(1).mean()
            best.append((E1, alpha, rho1, tilt, len(A), len(B), dA, dB))
best.sort(reverse=True)
for b in best[:6]: print(json.dumps({'E1': round(b[0], 4), 'alpha': round(b[1], 3), 'rho1': round(b[2], 3), 'tilt': round(b[3], 3), 'nA': b[4], 'nB': b[5], 'diamA': round(b[6], 3), 'diamB': round(b[7], 3)}))
