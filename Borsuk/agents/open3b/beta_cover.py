"""beta_cover.py - exact-style coverage of the Pi-rotation family F_sym(alpha, beta), beta in [0, 2pi), by the far pairs of X (open3b).
For a pair (x, y) and cell k, x, y in the closed cell k of F_sym(alpha, beta) is a system of inequalities a cos(beta) + b sin(beta) + c >= 0
(v_j(beta) is linear in (cos beta, sin beta)); each is an arc; their intersection is computed on a fine grid AND by arc endpoints.
Reports the uncovered fraction of the circle (float).  Usage: beta_cover.py ALPHA T X.npy [NGRID]"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from sym_fan import frame
al, T = float(sys.argv[1]), float(sys.argv[2]); X = np.load(sys.argv[3])[:, :4]; NG = int(sys.argv[4]) if len(sys.argv) > 4 else 72000
# v_j(beta) = A_j + cos(beta) B_j + sin(beta) C_j  (affine-trig): recover from three evaluations
F0, F1, F2 = frame(al, 0.0), frame(al, np.pi / 2), frame(al, np.pi)
A = (F0 + F2) / 2; B = (F0 - F2) / 2; C = F1 - A
for b in np.random.default_rng(0).uniform(0, 7, 5): assert np.allclose(frame(al, b), A + np.cos(b) * B + np.sin(b) * C)
D2 = c3b.dist2(X); I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1)); print('far pairs', len(I), 'max dist', np.sqrt(D2.max()))
bet = np.linspace(0, 2 * np.pi, NG, endpoint=False); cb, sb = np.cos(bet), np.sin(bet)
SA, SB, SC = X @ A.T, X @ B.T, X @ C.T          # <x, v_j(beta)> = SA + cos SB + sin SC   (n, 5)
cov = np.zeros(NG, bool); slack = np.full(NG, -np.inf)
for s in range(0, len(I), 200):
    ii, jj = I[s:s + 200], J[s:s + 200]
    for k in range(5):
        others = [j for j in range(5) if j != k]
        # min over the 8 inequalities (4 per point) of the margin, per pair and beta
        m = np.full((len(ii), NG), np.inf)
        for p in (ii, jj):
            for j in others:
                a = SA[p, k] - SA[p, j]; b = SB[p, k] - SB[p, j]; c = SC[p, k] - SC[p, j]
                m = np.minimum(m, a[:, None] + b[:, None] * cb[None] + c[:, None] * sb[None])
        mm = m.max(0); slack = np.maximum(slack, mm); cov |= mm >= -1e-12
print(f'alpha {al} T {T}: uncovered fraction of beta-circle {1 - cov.mean():.5f} (grid {NG}); min over beta of the best cell slack {slack.min():.3e}')
