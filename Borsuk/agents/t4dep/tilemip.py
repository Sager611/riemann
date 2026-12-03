"""tilemip.py (agent t4dep): NUMERICAL pilot for a convex-tiling barrier: is there a 5-colouring of a finite S in Omega_4 with no
monochromatic pair at distance >= T whose colour classes are pairwise strictly linearly separable (necessary for every tiling of
Omega_4 by 5 closed convex cells of diameter < T, e.g. power-diagram / T4-type contact rules)?  MILP (scipy/HiGHS), big-M.
Usage: tilemip.py q01,..,q23 T NPTS SEED [TIMELIMIT]"""
import sys, time, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from t4dlib import tet
q = [float(v) for v in sys.argv[1].split(',')]; T = float(sys.argv[2]); NP = int(sys.argv[3]); seed = int(sys.argv[4])
TL = float(sys.argv[5]) if len(sys.argv) > 5 else 600
X, r, lam = tet(q); R = np.sqrt(r); P = np.c_[X, np.zeros(4)]; rng = np.random.default_rng(seed)
def boundary(n):
    D = rng.normal(size=(n, 4)); D /= np.linalg.norm(D, axis=1, keepdims=True); s = np.full(n, R)
    for p in P:
        dp = D @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
    pos = D[:, 3] > 1e-12; s[pos] = np.minimum(s[pos], 0.5 / D[pos, 3]); return D * s[:, None] * (1 - 1e-9)
# candidate pool: boundary points; keep those with many far partners (the constrained ones)
pool = boundary(int(__import__('os').environ.get('POOL', '6000')))
far_deg = np.zeros(len(pool))
for i0 in range(0, len(pool), 100):
    far_deg[i0:i0 + 100] = ((((pool[i0:i0 + 100, None, :] - pool[None]) ** 2).sum(2)) >= T * T).sum(1)
idx = np.argsort(-far_deg)[:NP * 4]; S = pool[rng.choice(idx, NP, replace=False)]
S = np.vstack([P, S]); n = len(S)
DD = ((S[:, None, :] - S[None]) ** 2).sum(2); far = [(i, j) for i in range(n) for j in range(i + 1, n) if DD[i, j] >= T * T]
print('points', n, 'far pairs', len(far), 'r', round(r, 4), flush=True)
K = 5; pairs = [(k, l) for k in range(K) for l in range(k + 1, K)]
nx = n * K; nh = len(pairs) * 5; nv = nx + nh
def xi(p, k): return p * K + k
def hi(pi, t): return nx + pi * 5 + t
B = 50.0; M = 2 * (4 * B * 0.62 + B) + 2
rows = []; lo = []; up = []
A = lil_matrix((n + len(far) * K + 2 * n * len(pairs), nv)); ri = 0
for p in range(n):
    for k in range(K): A[ri, xi(p, k)] = 1
    lo.append(1); up.append(1); ri += 1
for (i, j) in far:
    for k in range(K): A[ri, xi(i, k)] = 1; A[ri, xi(j, k)] = 1; lo.append(-np.inf); up.append(1); ri += 1
for pi, (k, l) in enumerate(pairs):
    for p in range(n):
        # n.p - c <= -1 + M(1 - x_pk)  ->  n.p - c + M x_pk <= M - 1
        for t in range(4): A[ri, hi(pi, t)] = S[p, t]
        A[ri, hi(pi, 4)] = -1; A[ri, xi(p, k)] = M; lo.append(-np.inf); up.append(M - 1); ri += 1
        # n.p - c >= 1 - M(1 - x_pl)  ->  n.p - c - M x_pl >= 1 - M
        for t in range(4): A[ri, hi(pi, t)] = S[p, t]
        A[ri, hi(pi, 4)] = -1; A[ri, xi(p, l)] = -M; lo.append(1 - M); up.append(np.inf); ri += 1
A = A[:ri].tocsr()
integrality = np.r_[np.ones(nx), np.zeros(nh)]
lb = np.r_[np.zeros(nx), -B * np.ones(nh)]; ub = np.r_[np.ones(nx), B * np.ones(nh)]
# symmetry breaking: the four contacts get colours of a fixed pattern only if they are pairwise far; else fix contact 0 -> colour 0
lb[xi(0, 0)] = 1
t0 = time.time()
res = milp(np.zeros(nv), constraints=LinearConstraint(A, lo, up), integrality=integrality, bounds=Bounds(lb, ub), options={'time_limit': TL, 'disp': False})
print('status', res.status, res.message, 'time', round(time.time() - t0, 1), flush=True)
if res.x is not None:
    col = np.argmax(res.x[:nx].reshape(n, K), 1); print('colour counts', np.bincount(col, minlength=K).tolist())
    np.save(sys.argv[6] if len(sys.argv) > 6 else 'Borsuk/agents/t4dep/out/tilemip_col.npy', np.c_[S, col])
