"""petfan.py — rotating-pair criterion for central simplex fans (apex o), agent low5. NUMERICAL exploration.
Fan Q: cone a = {x : <x, Q u_a> >= <x, Q u_b> for all b} (u = geom5.simplex_dirs()). For a direction pair (s, t) strictly inside the
reference cone a, the rays Q s, Q t lie strictly inside cone a of fan Q; if |X(Qs) - X(Qt)| >= 1 (X = boundary point of Omega5 on the
ray), the 7-point set contacts + a unit pair on these rays is admissible and lies in one cone: fan Q fails (any tie-breaking).
h_D(Q) = max over D of |X(Qs) - X(Qt)|. D = 15 Petersen pairs (edge midpoints n_bc = -(u_b+u_c)/|.|, n_de, a = 5th index) pushed
toward u_a by delta, plus optional extra pairs. Prints min over Q (random + local refinement) of h_D. Usage: petfan.py CONF delta NRAND NREF seed"""
import numpy as np, sys, json, time, itertools
from scipy.optimize import minimize
from scipy.linalg import expm
sys.path.insert(0, '.')
from geom5 import simplex_dirs
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = float(J['r']); DEL = float(sys.argv[2]); NR = int(sys.argv[3]); NREF = int(sys.argv[4])
rng = np.random.default_rng(int(sys.argv[5])); R = np.sqrt(r); U = simplex_dirs(); U = U / np.linalg.norm(U, axis=1, keepdims=True); t0 = time.time()
def unit(v): return v / np.linalg.norm(v, axis=-1, keepdims=True)
S, T = [], []
for a in range(5):
    rest = [b for b in range(5) if b != a]
    for (b, c) in [(rest[0], rest[1]), (rest[0], rest[2]), (rest[0], rest[3])]:
        d, e = [x for x in rest if x not in (b, c)]
        S.append(unit(unit(-(U[b] + U[c])) + DEL * U[a])); T.append(unit(unit(-(U[d] + U[e])) + DEL * U[a]))
S = np.array(S); T = np.array(T)
# check strict interiority
for (s, t, a) in zip(S, T, np.repeat(np.arange(5), 3)):
    for z in (s, t):
        g = U @ z; assert np.argmax(g) == a and np.sort(g)[-1] - np.sort(g)[-2] > 1e-9
def ray(V):
    s = np.full(V.shape[:-1], R)
    for p in P:
        b = V @ p; s = np.minimum(s, b + np.sqrt(b * b + 1 - r))
    return V * s[..., None]
def h(Q):
    return float(np.linalg.norm(ray(S @ Q.T) - ray(T @ Q.T), axis=1).max())
def hvec(Qs):  # batch
    A = ray(np.einsum('nij,kj->nki', Qs, S)); B = ray(np.einsum('nij,kj->nki', Qs, T))
    return np.linalg.norm(A - B, axis=2).max(1)
def randO4(n):
    Z = rng.normal(size=(n, 4, 4)); Qs = np.linalg.qr(Z)[0]
    return Qs
vals = []; best = []
for comp in (0, 1):
    for chunk in range(NR // 2000):
        Qs = randO4(2000); det = np.linalg.det(Qs); Qs[det * (1 if comp == 0 else -1) < 0, :, 0] *= -1
        v = hvec(Qs); vals.append(v); k = np.argsort(v)[:5]; best += [(float(v[i]), Qs[i]) for i in k]
best.sort(key=lambda z: z[0]); out = []
def skew(th):
    A = np.zeros((4, 4)); iu = np.triu_indices(4, 1); A[iu] = th; return A - A.T
for v0, Q0 in best[:NREF]:
    res = minimize(lambda th: h(Q0 @ expm(skew(th))), np.zeros(6), method='Nelder-Mead', options={'xatol': 1e-7, 'fatol': 1e-8, 'maxiter': 4000})
    out.append((round(float(res.fun), 5), round(v0, 5)))
allv = np.concatenate(vals)
print(json.dumps({'conf': sys.argv[1], 'r': r, 'delta': DEL, 'min_random': round(float(allv.min()), 5), 'quantiles_random': [round(float(q), 4) for q in np.quantile(allv, [0.001, 0.01, 0.1, 0.5])], 'refined': sorted(out)[:8], 'sec': round(time.time() - t0)}))
