import numpy as np, sys
# contacts for a triangle with circumradius^2 r and angles (A, B, C) in degrees: vertices at central angles 2C, 2A, 2B apart
r = float(sys.argv[1]); A, B = float(sys.argv[2]), float(sys.argv[3]); C = 180 - A - B; out = sys.argv[4]
R = np.sqrt(r); th = np.radians([90, 90 + 2 * C, 90 + 2 * C + 2 * A])
P = np.c_[R * np.cos(th), R * np.sin(th), np.zeros((3, 2))]
D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1)); print('sides', np.round(D[np.triu_indices(3, 1)], 4), 'centroid', P.mean(0)[:2])
np.save(out, P)
