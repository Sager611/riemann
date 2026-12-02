"""starET.py - E_T of the continuum contact star X_0 = {p_0} ∪ Σ_0 at r = 1/3 (open3b adversary curve for ub): dense Fibonacci grid of
NY points on Σ_0 plus their exact antipodes; pairs: (p_0, y) (all exactly 1) and the pairs of Σ_0 points at distance >= T; closed cells.
Usage: starET.py NY NR T..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
NY, NR = int(sys.argv[1]), int(sys.argv[2]); R = 1 / np.sqrt(3); p0 = np.array([0, R, 0, 0.0]); rng = np.random.default_rng(3)
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M_ = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs)
k = np.arange(NY) + 0.5; z = 1 - 2 * k / NY; ph = np.pi * (1 + 5 ** 0.5) * k; rr = np.sqrt(1 - z * z)
U3 = np.c_[rr * np.cos(ph), rr * np.sin(ph), z]; U3 = np.vstack([U3, -U3])            # grid closed under antipodes
Y = np.zeros((len(U3), 4)); Y[:, 0] = U3[:, 0] / 2; Y[:, 2] = U3[:, 1] / 2; Y[:, 3] = U3[:, 2] / 2; Y += -p0 / 2
X = np.vstack([p0, Y]); n = len(X)
for T in map(float, sys.argv[3:]):
    # pairs of Σ_0 points at distance >= T  <=>  <u, u'> <= 1 - 2 T^2  (points c + u/2)
    I, J = [], []
    for s in range(0, len(U3), 500):
        G = U3[s:s + 500] @ U3.T; a, b = np.nonzero(G <= 1 - 2 * T * T + 1e-12); keep = s + a < b
        I.append(1 + s + a[keep]); J.append(1 + b[keep])
    I = np.concatenate(I); J = np.concatenate(J); nint = len(I)
    I = np.r_[np.zeros(len(Y), int), I]; J = np.r_[np.arange(1, n), J]
    bad = np.zeros((NR, 5), bool); badc = np.zeros((NR, 5), bool)
    for s in range(0, NR, 25):
        S = np.einsum('pd,nkd->npk', X, DIRS[s:s + 25]); inc = S >= S.max(2, keepdims=True) - 1e-9
        for t in range(0, len(I), 3000):
            hit = np.any(inc[:, I[t:t + 3000]] & inc[:, J[t:t + 3000]], 1); bad[s:s + 25] |= hit
            if t < len(Y): badc[s:s + 25] |= np.any(inc[:, I[t:min(t + 3000, len(Y))]] & inc[:, J[t:min(t + 3000, len(Y))]], 1)
    print(f'T {T}: Σ_0 grid {len(U3)} (antipode-closed), internal pairs >= T {nint}; E_T ≈ {bad.sum(1).mean():.4f} (contact pairs alone {badc.sum(1).mean():.4f})', flush=True)
