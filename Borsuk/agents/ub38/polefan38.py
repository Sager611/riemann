#!/usr/bin/env python3
"""polefan38.py (agent ub38): X-free test of the pole fan (v_0 = s*n, twist g in SO(3) on H) on Omega cap {s' y_4 >= -beta}.
For NTW twists: max over the 5 cells of the numerical cell diameter (bodydiam38). Reports the best twist and the X-free union bound.
Usage: polefan38.py MODE r beta side_fan side_body NTW   (side = +1/-1)"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from geo38 import reg_tet, short_vertex
from bodydiam38 import diam
mode, r, beta, sf, sb, NTW = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6])
P = reg_tet(r) if mode == 'reg' else short_vertex(r); n = np.array([0, 0, 0, 1.0])
balls = [(np.zeros(4), r)] + [(p, 1.0) for p in P]
cut = [(np.array([0, 0, 0, -sb]), beta)]  # sb*y4 >= -beta
T = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
rng = np.random.default_rng(5)
M = rng.normal(size=(NTW, 3, 3)); Qg, Rr = np.linalg.qr(M); G = Qg * np.sign(np.diagonal(Rr, axis1=1, axis2=2))[:, None, :]
# include the Procrustes-aligned twist (t_a -> contact directions in H)
Ph = P[:, :3] / np.linalg.norm(P[:, :3], axis=1, keepdims=True)
U, S, Vt = np.linalg.svd(Ph.T @ T); Ga = U @ Vt
if np.linalg.det(Ga) < 0: U[:, -1] *= -1; Ga = U @ Vt
G = np.concatenate([Ga[None], G])
res = []
for gi, g in enumerate(G):
    t = (g @ T.T).T
    V = np.vstack([sf * n, np.hstack([np.sqrt(15) / 4 * t, -sf / 4 * np.ones((4, 1))])])
    assert np.allclose(V @ V.T, 1.25 * np.eye(5) - 0.25)
    ds = []
    for k in range(5):
        hs = [(V[j] - V[k], 0.0) for j in range(5) if j != k] + cut
        ds.append(diam(balls, hs, rng, ns=30, polish=4)[0])
    res.append(ds)
res = np.array(res); mx = res.max(1)
print('mode %s r %.4f beta %.3f fan side %+d body side %+d: aligned twist cells %s; best of %d twists: max cell %.4f (cells %s); X-free E over twists %.3f; P(max<1) %.3f' % (
    mode, r, beta, sf, sb, np.round(res[0], 4), NTW, mx.min(), np.round(res[np.argmin(mx)], 4), (res >= 1).sum(1).mean(), (mx < 1).mean()), flush=True)

