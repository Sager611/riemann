"""cpdsearch.py (agent t4dep): NUMERICAL multistart search over coloured power diagrams (K sites, 5 colours) at one configuration.
Init families: t4 (cap + Voronoi cylinders, random C, tilt), polefan (central regular simplex fan with axis v0 = +-n, others aligned to
contacts, random twist), fan (Haar-random central regular simplex fan), plus K-5 extra random sites with random colours.
Usage: cpdsearch.py q01,..,q23 NRUNS SEED OUT.jsonl [ITERS]"""
import sys, json, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet, starts, omega_parts
from cpd import evaluate, slp
q = [float(v) for v in sys.argv[1].split(',')]; NR = int(sys.argv[2]); seed = int(sys.argv[3]); OUT = sys.argv[4]
IT = int(sys.argv[5]) if len(sys.argv) > 5 else 80
X, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X, r); rng = np.random.default_rng(seed); R = np.sqrt(r)
def simplex5():
    V = np.eye(5) - 0.2; U, S, Vt = np.linalg.svd(V); B = U[:, :4] * S[:4]; return B / np.linalg.norm(B, axis=1, keepdims=True)  # 5 unit vectors in R^4
def haar():
    Q, Rm = np.linalg.qr(rng.normal(size=(4, 4))); return Q * np.sign(np.diag(Rm))
def init(kind):
    th = np.zeros((5, 5))
    if kind == 't4':
        C = rng.uniform(-0.3, -0.15); lam = rng.uniform(2, 8); th[0] = [0, 0, 0, -lam, lam * C]
        for i in range(4): th[1 + i, :3] = X[i] / R
        th[:, :4] += 0.1 * rng.normal(size=(5, 4))
    elif kind == 'polefan':
        s = rng.choice([-1, 1]); T = X / R; V = [np.r_[0, 0, 0, s]] + [np.r_[np.sqrt(15) / 4 * T[a], -s / 4] for a in range(4)]
        V = np.array(V); ang = rng.uniform(0, 0.4); Ax = rng.normal(size=3); Ax /= np.linalg.norm(Ax)
        K3 = np.array([[0, -Ax[2], Ax[1]], [Ax[2], 0, -Ax[0]], [-Ax[1], Ax[0], 0]]); Rot = np.eye(3) + np.sin(ang) * K3 + (1 - np.cos(ang)) * K3 @ K3
        V[:, :3] = V[:, :3] @ Rot.T; th[:, :4] = V; th[:, 4] = 0.05 * rng.normal(size=5)
    else:
        th[:, :4] = simplex5() @ haar().T; th[:, 4] = 0.05 * rng.normal(size=5)
    return th
import os
kinds = os.environ.get('KINDS', 't4,polefan,fan').split(',')
KLIST = [int(v) for v in os.environ.get('KLIST', '5,5,6,7').split(',')]
with open(OUT, 'a') as f:
    for run in range(NR):
        kind = kinds[run % len(kinds)]; K = int(rng.choice(KLIST)); th = init(kind); col = list(range(5))
        if K > 5:
            ex = rng.normal(size=(K - 5, 5)) * [1, 1, 1, 1, 0.1]; ex[:, :4] /= np.linalg.norm(ex[:, :4], axis=1, keepdims=True)
            th = np.vstack([th, ex]); col += [int(c) for c in rng.integers(0, 5, K - 5)]
        t0 = time.time()
        try:
            th2, val, cm = slp(th, col, cen, r2, A0, b0, IT, log=False)
        except Exception as e:
            print('ERR', e, flush=True); continue
        rec = {'q': q, 'r': r, 'kind': kind, 'K': K, 'col': col, 'val': val, 'cells': cm, 'theta': th2.tolist(), 't': time.time() - t0, 'seed': seed, 'run': run}
        f.write(json.dumps(rec) + '\n'); f.flush()
        print(run, kind, K, round(val, 5), round(time.time() - t0, 1), flush=True)
