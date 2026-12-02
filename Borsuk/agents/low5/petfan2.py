"""petfan2.py — rotating-pair criterion with grid pairs (agent low5). NUMERICAL. Directions of the reference cone a (spherical
tetrahedron with vertices -u_e, e != a) on a barycentric grid of resolution k, pushed toward u_a by delta (strict interior); for fan Q,
h_k(Q) = max over a and grid pairs (s, t) in cone a of |X(Qs) - X(Qt)| (<= the fan value; -> the apex-o fan value as k grows).
Prints min over Q (random + Nelder-Mead). Usage: petfan2.py CONF k delta NRAND NREF seed"""
import numpy as np, sys, json, time, itertools
from scipy.optimize import minimize
from scipy.linalg import expm
sys.path.insert(0, '.')
from geom5 import simplex_dirs
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = float(J['r']); K = int(sys.argv[2]); DEL = float(sys.argv[3])
NR = int(sys.argv[4]); NREF = int(sys.argv[5]); rng = np.random.default_rng(int(sys.argv[6])); R = np.sqrt(r)
U = simplex_dirs(); U = U / np.linalg.norm(U, axis=1, keepdims=True); t0 = time.time()
def unit(v): return v / np.linalg.norm(v, axis=-1, keepdims=True)
bary = np.array([m for m in itertools.product(range(K + 1), repeat=4) if sum(m) == K], float) / K
G = []
for a in range(5):
    V = -U[[e for e in range(5) if e != a]]
    D = unit(unit(bary @ V) + DEL * U[a]); G.append(D)
    g = D @ U.T; srt = np.sort(g, 1); assert (np.argmax(g, 1) == a).all() and (srt[:, -1] - srt[:, -2] > 1e-9).all()
G = np.array(G)  # 5 x m x 4
m = G.shape[1]
def ray(V):
    s = np.full(V.shape[:-1], R)
    for p in P:
        b = V @ p; s = np.minimum(s, b + np.sqrt(b * b + 1 - r))
    return V * s[..., None]
def hbatch(Qs):
    X = ray(np.einsum('nij,akj->naki', Qs, G))  # n x 5 x m x 4
    nx = (X * X).sum(-1)
    D2 = nx[..., :, None] + nx[..., None, :] - 2 * np.einsum('naki,nali->nakl', X, X)
    return np.sqrt(np.maximum(D2.reshape(len(Qs), -1).max(1), 0))
def h(Q): return float(hbatch(Q[None])[0])
def skew(th):
    A = np.zeros((4, 4)); iu = np.triu_indices(4, 1); A[iu] = th; return A - A.T
vals = []; best = []; B = max(1, 40000 // (m * m))
for comp in (0, 1):
    for chunk in range(0, NR // 2, B):
        Qs = np.linalg.qr(rng.normal(size=(B, 4, 4)))[0]; det = np.linalg.det(Qs); Qs[det * (1 if comp == 0 else -1) < 0, :, 0] *= -1
        v = hbatch(Qs); vals.append(v); k = np.argsort(v)[:3]; best += [(float(v[i]), Qs[i]) for i in k]
best.sort(key=lambda z: z[0]); out = []
for v0, Q0 in best[:NREF]:
    res = minimize(lambda th: h(Q0 @ expm(skew(th))), np.zeros(6), method='Nelder-Mead', options={'xatol': 1e-6, 'fatol': 1e-7, 'maxiter': 3000})
    out.append((round(float(res.fun), 5), round(v0, 5)))
allv = np.concatenate(vals)
print(json.dumps({'conf': sys.argv[1], 'r': r, 'k': K, 'pts_per_cone': int(m), 'delta': DEL, 'min_random': round(float(allv.min()), 5), 'quantiles_random': [round(float(q), 4) for q in np.quantile(allv, [0.001, 0.01, 0.1, 0.5])], 'refined': sorted(out)[:6], 'sec': round(time.time() - t0)}))
