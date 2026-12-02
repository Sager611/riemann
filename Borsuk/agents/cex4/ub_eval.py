#!/usr/bin/env python3
"""cex4: E[# closed cells of a Haar-random central simplex fan containing a pair at distance >= T] for a finite admissible set
(open3b's lemma UB(T): E < 1 for every compact admissible X => compact crux at r = 1/3).  Fresh Haar sample of NF fans.
Usage: ub_eval.py SET.npy T NF SEED"""
import sys, numpy as np
def _haar4(rng):
    """Haar-distributed 4x4 orthogonal matrix (QR of a Gaussian with the sign correction of diag(R))."""
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); return Qh * np.sign(np.diag(Rh))

X = np.load(sys.argv[1]); T = float(sys.argv[2]); NF = int(sys.argv[3]); rng = np.random.default_rng(int(sys.argv[4]))
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])
R2 = 1 / 3; rho = np.sqrt(max(T * T - 5 * R2 / 9, 0)) - 2 * np.sqrt(R2) / 3
nn = (X * X).sum(1); Z = X[nn >= rho * rho - 1e-12]; zn = (Z * Z).sum(1)
# far pairs (>= T) among the shell points; a cell is bad iff it contains both ends of some far pair
I, J = [], []
for s in range(0, len(Z), 1000):
    D = zn[s:s + 1000, None] + zn[None] - 2 * Z[s:s + 1000] @ Z.T; a, b = np.nonzero(D >= T * T - 1e-12); a = a + s; k = a < b; I.append(a[k]); J.append(b[k])
I = np.concatenate(I); J = np.concatenate(J)
cnt = np.zeros(NF); good = 0
for f in range(NF):
    Q = _haar4(rng); U = V5 @ Q.T
    S = Z @ U.T; mx = S.max(1, keepdims=True); inc = S >= mx - 1e-12           # closed cells
    both = inc[I] & inc[J]; bad_cells = both.any(0).sum(); cnt[f] = bad_cells; good += bad_cells == 0
print('%s N=%d shell=%d far_pairs=%d  E[#bad cells]=%.4f (+-%.4f)  P(good fan)=%.3f' % (sys.argv[1].split('/')[-1], len(X), len(Z), len(I), cnt.mean(), cnt.std() / np.sqrt(NF), good / NF))
