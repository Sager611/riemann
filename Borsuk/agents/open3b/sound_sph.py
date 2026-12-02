"""sound_sph.py - soundness test of the spherical box abstraction (open3b): for random REAL spherical admissible sets X and random fans,
real blocking (same-cell pair at angle >= thT) must imply box-level blocking (pair of X's boxes with common reachable cell and
max-angle >= thT, min-angle <= 120).  Usage: sound_sph.py m T TRIALS SEED"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
m, T, TR, seed = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(seed)
thT = 2 * np.arcsin(T / (2 * c3b.R)); cT = np.cos(thT); C120 = np.radians(120); Ph = c3b.P / c3b.R
g = np.linspace(-1, 1, m + 1)
def box_of(u):
    i = int(np.argmax(np.abs(u))); sg = np.sign(u[i]); oth = [j for j in range(4) if j != i]; t = u[oth] / abs(u[i])
    idx = np.clip(np.floor((t + 1) / 2 * m).astype(int), 0, m - 1); lo = g[idx]; hi = g[idx + 1]
    ctr = np.zeros(4); ctr[i] = sg; ctr[oth] = (lo + hi) / 2; ctr /= np.linalg.norm(ctr); r = 0
    for cx in range(8):
        sel = np.array([(cx >> 0) & 1, (cx >> 1) & 1, (cx >> 2) & 1]); cor = np.where(sel == 1, hi, lo)
        U = np.zeros(4); U[i] = sg; U[oth] = cor; U /= np.linalg.norm(U); r = max(r, np.arccos(np.clip(U @ ctr, -1, 1)))
    return ctr, r
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
viol = 0; nreal = 0
for tr in range(TR):
    # random real spherical admissible set: greedy random points within 120 deg of all
    X = list(Ph)
    for _ in range(rng.integers(3, 25)):
        for _ in range(200):
            z = rng.normal(size=4); z /= np.linalg.norm(z)
            if np.all(np.array(X) @ z >= -0.5): X.append(z); break
    X = np.array(X); B = [box_of(x) for x in X[3:]]
    cen = np.vstack([Ph] + [b[0] for b in B]); rad = np.r_[np.zeros(3), [b[1] for b in B]]
    A = rng.normal(size=(4, 4)); Q, Rr = np.linalg.qr(A); Q = Q * np.sign(np.diag(Rr)); D = V5 @ Q.T
    C = np.argmax(X @ D.T, 1); G = X @ X.T
    real = any(G[i, j] <= cT and C[i] == C[j] for i in range(len(X)) for j in range(i + 1, len(X)))
    if not real: continue
    nreal += 1
    S = cen @ D.T; eps = 2 * np.sin(rad / 2); reach = (S - S.max(1, keepdims=True)) >= -2 * eps[:, None]
    ang = np.arccos(np.clip(cen @ cen.T, -1, 1))
    box = any(ang[i, j] + rad[i] + rad[j] >= thT - 1e-9 and ang[i, j] - rad[i] - rad[j] <= C120 + 1e-9 and np.any(reach[i] & reach[j]) for i in range(len(X)) for j in range(i + 1, len(X)))
    if not box:
        viol += 1
        for i in range(len(X)):
            for j in range(i + 1, len(X)):
                if G[i, j] <= cT and C[i] == C[j]:
                    print('VIOL pair', i, j, 'real angle', np.degrees(np.arccos(G[i, j])), 'cell', C[i], 'box ang', np.degrees(ang[i, j]), 'radii', np.degrees(rad[i]), np.degrees(rad[j]), 'reach i', reach[i].astype(int), 'reach j', reach[j].astype(int), 'admissible pair', G[i,j] >= -0.5)
print('real-blocked cases', nreal, 'soundness violations', viol)



