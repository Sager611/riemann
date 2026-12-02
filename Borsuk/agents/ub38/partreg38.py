#!/usr/bin/env python3
"""partreg38.py (agent ub38): sphere partner regions of contacts. For a contact configuration (4 contacts in H = e4-perp, or JSON),
sample the 2-sphere S(p_a,1) cap S(0,R) (rows: y = c p_a + rho w, w unit, w perp p_a), keep points within 1 of all contacts,
report z = y_4 range, diameters of regions and cross distances, and the X-free star capture of the region (sphere part only).
Usage: partreg38.py MODE r [NS] ; MODE = reg | short"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from anat38 import haar, cells
mode, r = sys.argv[1], float(sys.argv[2]); NS = int(sys.argv[3]) if len(sys.argv) > 3 else 4000
R = np.sqrt(r)
def reg_tet(r):
    s = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
    return np.hstack([s * np.sqrt(r), np.zeros((4, 1))])
def short_vertex(r):
    # crux3 m4_structure C: unit triangle q1 q2 q3 with centre lifted by h, q4 mirror of q3 in span(0,q1,q2); here in H = R^3 x {0}
    h = np.sqrt(r - 1 / 3)
    t = np.array([[1, 0, 0], [-0.5, np.sqrt(3) / 2, 0], [-0.5, -np.sqrt(3) / 2, 0]]) / np.sqrt(3)  # unit triangle, circumradius 1/sqrt3, plane z3=0
    q = t - np.array([0, 0, h])  # centre 0 at height h above the plane
    # q4: mirror of q3 in plane span(0, q1, q2)
    nrm = np.cross(q[0], q[1]); nrm /= np.linalg.norm(nrm)
    q4 = q[2] - 2 * (q[2] @ nrm) * nrm
    Q = np.vstack([q, q4])
    return np.hstack([Q, np.zeros((4, 1))])
P = reg_tet(r) if mode == 'reg' else short_vertex(r)
assert np.allclose((P ** 2).sum(1), r)
D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1)); print('contact dists', np.round(D[np.triu_indices(4, 1)], 4))
lam = np.linalg.lstsq(np.vstack([P.T, np.ones(4)]), np.r_[np.zeros(4), 1], rcond=None)[0]; print('weights', np.round(lam, 4))
rng = np.random.default_rng(1)
c = (2 * r - 1) / (2 * r)  # cos theta_r
regs = []
for a in range(4):
    pa = P[a] / R
    W = rng.normal(size=(NS, 4)); W -= np.outer(W @ pa, pa); W /= np.linalg.norm(W, axis=1, keepdims=True)
    Y = R * (c * pa + np.sqrt(1 - c * c) * W)
    ok = np.all(((Y[:, None] - P[None]) ** 2).sum(-1) <= 1 + 1e-12, 1)
    Y = Y[ok]; regs.append(Y)
    print('contact %d: feasible fraction %.3f, z range [%.3f, %.3f]' % (a, ok.mean(), Y[:, 3].min(), Y[:, 3].max()))
for a in range(4):
    for b in range(a, 4):
        d = np.sqrt(((regs[a][:, None] - regs[b][None]) ** 2).sum(-1)).max()
        print('  max dist region %d - region %d: %.4f' % (a, b, d))
# same with + side only
print('z >= 0 parts:')
regp = [Y[Y[:, 3] >= 0] for Y in regs]
for a in range(4):
    for b in range(a, 4):
        d = np.sqrt(((regp[a][:, None] - regp[b][None]) ** 2).sum(-1)).max() if len(regp[a]) and len(regp[b]) else 0
        print('  max dist +region %d - +region %d: %.4f' % (a, b, d))

