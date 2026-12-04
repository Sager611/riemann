"""T1: numerical check of Lemma J and the frame form (DERIV.md §1-2)."""
import numpy as np
from jc import A, AI, Mop, DSIG, M0, V0, S0, LAM

rng = np.random.default_rng(1)
err = 0.0
for _ in range(20000):
    s, t = rng.random(4) * rng.random(4), rng.random(4) * rng.random(4)
    x, y = A @ s, A @ t
    u, m = x - y, (x + y) / 2
    sig = np.where(s - t >= 0, 1.0, -1.0)
    mu = np.minimum(s, t)
    err = max(err, np.max(np.abs(m - (Mop(sig) @ u + A @ mu))))
    mu2 = AI @ (m - Mop(sig) @ u)
    err = max(err, np.max(np.abs(mu2 - mu)))
print("Lemma J max error", err)
SIG = np.array([1.0, 1, -1, -1])
M = Mop(SIG)
e1 = (A[:, 0] - A[:, 1]) / np.sqrt(2.5)
e2 = (A[:, 2] - A[:, 3]) / np.sqrt(2.5)
F = np.stack([DSIG, V0, e1, e2])
print("frame orthonormal err", np.max(np.abs(F @ F.T - np.eye(4))))
print("M d =", M @ DSIG - S0 * V0, " M v0 - sqrt5/2 d =", M @ V0 - np.sqrt(5) / 2 * DSIG)
print("M e1 - e1/2 =", np.max(np.abs(M @ e1 - e1 / 2)), " M e2 + e2/2 =", np.max(np.abs(M @ e2 + e2 / 2)))
# theta-average identity
worst = 0.0
for _ in range(200):
    a1, a2 = rng.uniform(-0.5, 0.5, 2)
    Q, _r = np.linalg.qr(rng.normal(size=(2, 2)))
    Am = Q @ np.diag([a1, a2]) @ Q.T
    th = np.linspace(0, np.pi, 4001)[:-1]
    vals = [abs(np.linalg.det(Am - 0.5 * np.array([[np.cos(2 * h), np.sin(2 * h)], [np.sin(2 * h), -np.cos(2 * h)]]))) for h in th]
    worst = max(worst, abs(np.mean(vals) - (0.25 - a1 * a2)))
print("theta-average identity max error", worst)

