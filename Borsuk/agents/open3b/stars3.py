r"""stars3.py - admissible unions of partial contact stars (open3b, F23 weak-spot probe).  Σ_k = {x : |x| = R, |x - p_k| = 1} (2-sphere,
centre -p_k/2, radius 1/2).  Greedy: candidate points on the three stars (Fibonacci grids), random order with a bias to star KBIAS;
add a point if it is within distance 1 of all chosen points; optionally add its antipode on its star (-p_k - y) when admissible.
Usage: stars3.py NPER SEED BIAS OUT.npy   (BIAS = weights w1,w2,w3 for the visiting order)"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import c3b
NPER, SEED = int(sys.argv[1]), int(sys.argv[2]); W = np.array([float(v) for v in sys.argv[3].split(',')]); OUT = sys.argv[4]
rng = np.random.default_rng(SEED); R = 1 / np.sqrt(3); P = c3b.P[:3]
def star(k, na):
    p = P[k]; Q_, _ = np.linalg.qr(np.c_[p, rng.normal(size=(4, 3))]); E3 = Q_[:, 1:].T
    kk = np.arange(na) + 0.5; z = 1 - 2 * kk / na; th = np.pi * (1 + 5 ** 0.5) * kk; rr = np.sqrt(1 - z * z)
    S = np.c_[rr * np.cos(th), rr * np.sin(th), z]
    return -p / 2 + 0.5 * S @ E3
C = [star(k, NPER) for k in range(3)]
for k in range(3):
    assert np.allclose(np.linalg.norm(C[k], axis=1), R) and np.allclose(np.linalg.norm(C[k] - P[k], axis=1), 1)
cand = [(k, i) for k in range(3) for i in range(NPER)]
pr = np.array([W[k] for k, i in cand]); order = rng.choice(len(cand), size=len(cand), replace=False, p=pr / pr.sum())
X = [p for p in P]
for o in order:
    k, i = cand[o]; y = C[k][i]; Xa = np.array(X)
    if np.all(((Xa - y) ** 2).sum(1) <= 1 + 1e-12):
        X.append(y); ya = -P[k] - y
        if np.all(((np.array(X) - ya) ** 2).sum(1) <= 1 + 1e-12): X.append(ya)
X = np.array(X); np.save(OUT, X)
far = [int((np.abs(np.linalg.norm(X[3:] - P[k], axis=1) - 1) < 1e-9).sum()) for k in range(3)]
print(f'{OUT}: n {len(X)}, points on Σ_1,Σ_2,Σ_3: {far}, diameter {np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1).max()):.9f}')
