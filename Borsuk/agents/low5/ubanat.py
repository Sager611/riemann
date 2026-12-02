"""ubanat.py — anatomy of a UB adversary set (agent low5; NUMERICAL): radii, contact distances, far pairs (>= T) by type, stars around
contacts, angle distribution of far pairs. Usage: ubanat.py X.npy r [T=0.999]"""
import sys, json, numpy as np
X = np.load(sys.argv[1])[:, :4]; r = float(sys.argv[2]); T = float(sys.argv[3]) if len(sys.argv) > 3 else 0.999
P = X[:5]; Y = X[5:]; R = np.sqrt(r)
rad = np.linalg.norm(X, axis=1) / R
DC = np.sqrt(((X[:, None] - P[None]) ** 2).sum(2))           # distances to contacts
G = X @ X.T; nx = np.diag(G); D = np.sqrt(np.maximum(nx[:, None] + nx[None] - 2 * G, 0))
I, J = np.nonzero(np.triu(D >= T, 1))
def kind(i):
    if i < 5: return 'C'                                     # contact
    s = 'S' if rad[i] > 0.995 else 'i'                       # on (near) the sphere / interior
    u = int((DC[i] > 0.995).sum())                           # number of unit spheres S(p_a, 1) it (nearly) lies on
    return s + str(u)
from collections import Counter
kinds = Counter(kind(i) for i in range(len(X)))
pk = Counter('-'.join(sorted((kind(i), kind(j)))) for i, j in zip(I, J))
ang = np.degrees(np.arccos(np.clip((X[I] * X[J]).sum(1) / (np.linalg.norm(X[I], axis=1) * np.linalg.norm(X[J], axis=1)), -1, 1)))
star = [int(((I == a) | (J == a)).sum()) for a in range(5)]
deg = np.bincount(np.r_[I, J], minlength=len(X))
print(json.dumps({'n': len(X), 'point_kinds': dict(kinds.most_common()), 'far_pairs': int(len(I)), 'far_pair_kinds': dict(pk.most_common(8)),
  'stars_at_contacts': star, 'far_degree_quantiles': [int(q) for q in np.quantile(deg[5:], [0.5, 0.9, 0.99, 1.0])],
  'angle_quantiles_deg': [round(float(q), 1) for q in np.quantile(ang, [0, 0.1, 0.5, 0.9, 1.0])], 'radius_quantiles': [round(float(q), 4) for q in np.quantile(rad[5:], [0, 0.1, 0.5, 0.9])]}))
