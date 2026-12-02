#!/usr/bin/env python3
"""cex4: E_1 of a single maximal partial plane-star at r = 1/3 (agent cap's parametrisation, qw.py): focal q, offset φ, direction set
W = cap(w0, D(φ)/2) in the unit sphere of q^perp, pairs s_w = cos(60−φ) q + sin(60−φ) w, t_w = cos(60+φ) q − sin(60+φ) w (angle 120°),
D(φ) = arccos(−(1/2 + cos²(60+φ))/sin²(60+φ)) (cap's admissibility bound for diam W).  Points R·s_w, R·t_w (R² = 1/3) — exact unit
pairs.  Checks the max pairwise distance; E_1 on Haar fans (cells holding a pair).  Usage: plane_star.py PHI_DEG N NFAN SEED [WRAD_DEG]"""
import sys, numpy as np
ph, N, NF, SEED = np.radians(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(SEED)
R = 1 / np.sqrt(3); s5 = np.sqrt(5); V5 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))])
a60 = np.radians(60)
D = np.arccos(np.clip(-(0.5 + np.cos(a60 + ph) ** 2) / np.sin(a60 + ph) ** 2, -1, 1)); wr = np.radians(float(sys.argv[5])) if len(sys.argv) > 5 else D / 2
q = np.array([1.0, 0, 0, 0]); w0 = np.array([0, 1.0, 0, 0])
W = []
while sum(len(x) for x in W) < N:
    Z = rng.normal(size=(20000, 4)); Z[:, 0] = 0; Z /= np.linalg.norm(Z, axis=1, keepdims=True); W.append(Z[Z @ w0 >= np.cos(wr)])
W = np.vstack(W)[:N]
S = R * (np.cos(a60 - ph) * q + np.sin(a60 - ph) * W); T = R * (np.cos(a60 + ph) * q - np.sin(a60 + ph) * W)
P = np.vstack([S, T]); n2 = (P * P).sum(1); mx = 0
for s0 in range(0, len(P), 500): mx = max(mx, (n2[s0:s0 + 500, None] + n2[None] - 2 * P[s0:s0 + 500] @ P.T).max())
tot = 0
for f in range(NF):
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); Q = Qh * np.sign(np.diag(Rh)); U = V5 @ Q.T
    a = np.argmax(S @ U.T, 1); b = np.argmax(T @ U.T, 1); tot += len(np.unique(a[a == b]))
print('phi %5.1f  D(phi) %6.2f  W radius %6.2f  pairs %d  max dist %.9f  E_1 %.4f +- %.4f' % (np.degrees(ph), np.degrees(D), np.degrees(wr), len(W), np.sqrt(mx), tot / NF, np.sqrt(tot / NF / NF)))
