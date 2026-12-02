"""tstar.py - contact-free TRUNCATED star at r > 1/3 (open3b adversary for ub's M3): centre y0 on the circumsphere |x| = sqrt(r), its
sphere of unit partners Σ(y0) = {z : |z| = sqrt(r), |z - y0| = 1} (2-sphere, radius rho_S = sqrt((4r-1)/(4r)) > 1/2), truncated to a cap
of angular radius theta_c on Σ(y0) with chord diameter 1 (2 rho_S sin(theta_c) = 1), cap boundary sampled with exact opposite points.
Exact unit pairs: (y0, z) for z in the cap, (b, b') opposite boundary points.  Usage: tstar.py r NCAP NBND NR"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
r, NC, NB, NR = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); R = np.sqrt(r); rng = np.random.default_rng(6)
y0 = np.array([0, R, 0, 0.0]); cdot = (2 * r - 1) / 2                       # <z, y0> for |z - y0| = 1
c = cdot / r * y0; rhoS = np.sqrt(r - cdot ** 2 / r); thc = np.arcsin(1 / (2 * rhoS))
print(f'r {r}: unit-partner sphere radius {rhoS:.4f}, cap angular radius {np.degrees(thc):.2f} deg, partner angle {np.degrees(np.arccos(cdot / r)):.2f} deg')
B = np.array([[1.0, 0, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]])                  # basis of y0^perp; cap axis = e3 direction (any)
# cap interior: Fibonacci points on the cap {u : angle(u, e_axis) <= thc}
k = np.arange(NC) + 0.5; zc = 1 - (1 - np.cos(thc)) * k / NC; ph = np.pi * (1 + 5 ** 0.5) * k; rr = np.sqrt(1 - zc * zc)
Ucap = np.c_[rr * np.cos(ph), rr * np.sin(ph), zc]
tb = np.linspace(0, 2 * np.pi, NB, endpoint=False); Ub = np.c_[np.sin(thc) * np.cos(tb), np.sin(thc) * np.sin(tb), np.cos(thc) * np.ones(NB)]
U = np.vstack([Ucap, Ub]); Z = c + rhoS * (U @ B)
X = np.vstack([y0, Z]); n = len(X)
mx = max(float(c3b.dist2(X[s:s + 300], X).max()) for s in range(0, n, 300)); print(f'points {n}, max d^2 {mx:.12f}, |x|^2 max {np.max(np.sum(X*X,1)):.12f}')
ib = 1 + NC + np.arange(NB); I = np.r_[np.zeros(n - 1, int), ib[:NB // 2]]; J = np.r_[np.arange(1, n), ib[NB // 2:]]
d2 = np.sum((X[I] - X[J]) ** 2, 1); print(f'unit pairs {len(I)}: d^2 in [{d2.min():.12f}, {d2.max():.12f}]')
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M_ = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs); bad = np.zeros((NR, 5), bool); badc = np.zeros((NR, 5), bool)
for s in range(0, NR, 50):
    S = np.einsum('pd,nkd->npk', X, DIRS[s:s + 50]); inc = S >= S.max(2, keepdims=True) - 1e-9
    for t in range(0, len(I), 3000):
        h = np.any(inc[:, I[t:t + 3000]] & inc[:, J[t:t + 3000]], 1); bad[s:s + 50] |= h
    badc[s:s + 50] = np.any(inc[:, I[:n - 1]] & inc[:, J[:n - 1]], 1)
print(f'E_1 ≈ {bad.sum(1).mean():.4f} (centre pairs alone {badc.sum(1).mean():.4f})')
