#!/usr/bin/env python3
"""Check the 7-part cover of two-plane sections Y = P(n1^perp) u P(n2^perp) (agent n8, class 1).
Icosahedral 6-cell partition of RP^2 = P(W1), W1 = span(e2,e3,e4), pole e2 (one icosahedron vertex at the pole); L = span(e3,e4).
Checks: (i) cell angular diameter < 90 deg (pairwise |x.y| > 0 with consistent lifts); (ii) for the 5 non-polar cells:
lifts with x.y > 0 and p.p' > 0 (p = projection to L), so B_c(x,y) = c*a*a' + p.p' > 0 for all c in [0,1]."""
import numpy as np, itertools
phi = (1 + 5 ** 0.5) / 2
V = []
for s1 in (1, -1):
    for s2 in (1, -1):
        V += [(0, s1, s2 * phi), (s1, s2 * phi, 0), (s2 * phi, 0, s1)]
V = np.array(V, float); V /= np.linalg.norm(V, axis=1, keepdims=True)
# rotate so that one vertex is the pole (first coordinate = e2-axis)
v0 = V[0]; z = np.array([1.0, 0, 0]); ax = np.cross(v0, z); s = np.linalg.norm(ax); c = v0 @ z
K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]]) / s
Rm = np.eye(3) + s * K + (1 - c) * K @ K
V = V @ Rm.T
reps = []  # one per antipodal pair
for v in V:
    if not any(abs(abs(v @ r) - 1) < 1e-9 for r in reps): reps.append(v)
reps = np.array(reps); assert len(reps) == 6
rng = np.random.default_rng(0); P = rng.normal(size=(400000, 3)); P /= np.linalg.norm(P, axis=1, keepdims=True)
Dt = np.abs(P @ reps.T); lab = Dt.argmax(1)
pole = int(np.argmax(np.abs(reps[:, 0])))
for k in range(6):
    C = P[lab == k]; C = C * np.sign(C @ reps[k])[:, None]   # lift: hemisphere around the centre
    sub = C[rng.choice(len(C), min(len(C), 3000), replace=False)]
    G = sub @ sub.T; pp = sub[:, 1:] @ sub[:, 1:].T
    ang = np.degrees(np.arccos(np.clip(G.min(), -1, 1)))
    lat = np.degrees(np.arcsin(np.abs(sub[:, 0]).max()))
    msg = 'cell %d%s: max angle %.2f deg, min x.y %.4f' % (k, ' (pole)' if k == pole else '', ang, G.min())
    if k != pole: msg += ', min p.p %.4f, max |a| latitude %.2f deg, min |p| %.4f' % (pp.min(), lat, np.linalg.norm(sub[:, 1:], axis=1).min())
    print(msg)
