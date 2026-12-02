#!/usr/bin/env python3
"""col4_struct.py (agent crux3): structure of a saved colouring of a four-contact outer body (short-edge family).
Frame: e1 = hinge q1->q2, e3 = wing q4->q3, e2 = rest of H (towards the wing midpoint), e4 = n (frame up).
Usage: col4_struct.py INST.json COL.npy"""
import sys, json, numpy as np
inst = json.load(open(sys.argv[1])); A = np.load(sys.argv[2]); Z, zc = A[:, :4], A[:, 4].astype(int)
P = np.array(inst['centers']); r = inst['r']; R = np.sqrt(r)
D = np.sqrt(np.sum((P[:, None] - P[None]) ** 2, 2))
deg = np.sum(np.abs(D - 1) < 1e-6, 1)
hinge = [i for i in range(4) if deg[i] == 3]; wing = [i for i in range(4) if deg[i] < 3]
if len(hinge) != 2: hinge, wing = [0, 1], [2, 3]
q1, q2, q3, q4 = P[hinge[0]], P[hinge[1]], P[wing[0]], P[wing[1]]
e1 = (q2 - q1) / np.linalg.norm(q2 - q1)
e3 = q3 - q4; e3 -= (e3 @ e1) * e1; e3 /= np.linalg.norm(e3)
e4 = np.array([0, 0, 0, 1.0])
e2 = (q3 + q4) / 2 - (q1 + q2) / 2; e2 -= (e2 @ e1) * e1 + (e2 @ e3) * e3 + (e2 @ e4) * e4; e2 /= np.linalg.norm(e2)
F = np.vstack([e1, e2, e3, e4]); X = Z @ F.T; Q = P[[hinge[0], hinge[1], wing[0], wing[1]]] @ F.T
print('contacts in frame (q1,q2 hinge; q3,q4 wings):'); print(np.round(Q, 4))
near = np.argmin(np.sum((Z[:, None, :3] - P[None, [hinge[0], hinge[1], wing[0], wing[1]], :3]) ** 2, 2), 1)  # H-Voronoi of the contacts
ang = (np.degrees(np.arctan2(X[:, 3], X[:, 2])) + 360) % 360    # angle in the (e3, e4)-plane
rad = np.hypot(X[:, 2], X[:, 3])
print('n', len(Z), 'class sizes', np.bincount(zc, minlength=5).tolist())
for c in range(5):
    m = zc == c
    if not m.any(): continue
    Y = Z[m]; G = Y @ Y.T; nn = np.diag(G); dm = np.sqrt(max(0, (nn[:, None] + nn[None] - 2 * G).max()))
    cont = [k + 1 for k in range(4) if np.any(np.all(np.abs(Y - P[[hinge[0], hinge[1], wing[0], wing[1]][k]]) < 1e-6, 1))]
    print('class %d n %4d diam %.4f  x1 [%.2f,%.2f] x2 [%.2f,%.2f] x3 [%.2f,%.2f] x4 [%.2f,%.2f]  H-Voronoi counts %s' % (
        c, m.sum(), dm, X[m, 0].min(), X[m, 0].max(), X[m, 1].min(), X[m, 1].max(), X[m, 2].min(), X[m, 2].max(),
        X[m, 3].min(), X[m, 3].max(), np.bincount(near[m], minlength=4).tolist()))
    H = np.zeros((4, 8), int)
    for k, a, rr in zip(near[m], ang[m], rad[m]):
        if rr > 0.15: H[k, int(a // 45)] += 1
    print('   (e3,e4)-angle bins 0-45..315-360 (|proj|>.15), rows = H-Voronoi cell of q1,q2,q3,q4:')
    for row in H: print('    ', ' '.join('%4d' % v for v in row))
