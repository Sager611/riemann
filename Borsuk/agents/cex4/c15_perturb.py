#!/usr/bin/env python3
"""cex4: is the C15* obstruction to NC(β) stable below r = 1/3?  Perturbed C15*: contacts at radius R = sqrt r, poles y_i = R b̂_i,
crowns c_ik = y_i − u_ik with u_ik = −a p̂_k + sqrt(1−a²) b̂_i, a = min(1/2, sqrt(1 − 1/(4r))) (crowns on/inside the ball), and for each
ordered pole pair a 'pole partner' z_ij = y_i − w_ij on S(y_i, 1) ∩ S(0, R), w_ij the lens direction closest to (y_i − y_j)/|y_i − y_j|
(at r = 1/3, z_ij = y_j).  Saves the configuration (contacts first) and prints admissibility; then run nc_scan.py on it.
Usage: c15_perturb.py r OUT.npy"""
import sys, numpy as np
r_, OUT = float(sys.argv[1]), sys.argv[2]; R = np.sqrt(r_)
MODE = sys.argv[3] if len(sys.argv) > 3 else 'all'   # all | cyc | acyc | none
th = np.radians([90, 210, 330]); PH = np.c_[np.cos(th), np.sin(th), np.zeros(3), np.zeros(3)]
B = [np.array([0, 0, np.cos(np.radians(120 * i)), np.sin(np.radians(120 * i))]) for i in range(3)]
a = min(0.5, np.sqrt(max(0.0, 1 - 1 / (4 * r_))))
pts = [R * PH[k] for k in range(3)] + [R * b for b in B]
for i in range(3):
    for k in range(3):
        u = -a * PH[k] + np.sqrt(1 - a * a) * B[i]; pts.append(R * B[i] - u)
thL = np.arccos(min(1.0, 1 / (2 * R)))
for i in range(3):
    for j in range(3):
        if i == j: continue
        if MODE == 'none' or (MODE == 'cyc' and j != (i + 1) % 3) or (MODE == 'acyc' and j != (i - 1) % 3): continue
        d = (B[i] - B[j]) / np.linalg.norm(B[i] - B[j]); t = d - (d @ B[i]) * B[i]; t /= np.linalg.norm(t)
        w = np.cos(min(thL, np.radians(30))) * B[i] + np.sin(min(thL, np.radians(30))) * t
        z = R * B[i] - w
        if np.linalg.norm(z - R * B[j]) > 1e-12: pts.append(z)
X = np.array(pts); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2))
print('r %.4f  a %.4f  lens radius %.3f deg  points %d  max dist %.9f  max |x|^2 - r %.2e  deviation of pole-pole normal %.3f deg' % (r_, a, np.degrees(thL), len(X), D.max(), ((X * X).sum(1) - r_).max(), max(0, 30 - np.degrees(thL))))
bad = np.argwhere(np.triu(D > 1 + 1e-9, 1))
print('pairs > 1:', len(bad), [(int(i), int(j), round(float(D[i, j]), 5)) for i, j in bad[:10]])
np.save(OUT, X)
