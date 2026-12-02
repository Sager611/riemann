"""crux5ext.py — transport cex4's certified crux set (46 points, 3 contacts, r = 1/3, beta5 >= 0.9027929, DRAT) into an EXACT admissible
FIVE-contact set (agent low5): R = 5592405/2^24; two extra rational contacts p4, p5 on the sphere in directions within distance < 1 of all
crux points (sampled feasible set), the crux triangle tilted by a tiny vector so that o = sum lam_a p_a with all five lam_a > 0 (lam_4,
lam_5 ~ LAM), crux non-contact points shrunk toward o by (1 - KAPPA) and rounded to Z/2^28. Output in exactify5 format; check with
exactverify5.py and certify with betacert5.py. Usage: crux5ext.py OUT.json [LAM=1e-6] [KAPPA=1e-5] [seed=1]"""
import sys, json, math, numpy as np
from fractions import Fraction as Fr
OUT = sys.argv[1]; LAM = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-6; KAPPA = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-5
rng = np.random.default_rng(int(sys.argv[4]) if len(sys.argv) > 4 else 1)
J = json.load(open('../cex4/out/tstar_r333_cert.json')); s3 = math.sqrt(3.0)
X = np.array([[float(Fr(a)) + float(Fr(b)) * s3 for a, b in p] for p in J['points']]); r0 = 1 / 3
DEN = 4096; k = int(round(r0 * DEN * DEN)); R = Fr(k, DEN * DEN); sc = math.sqrt(float(R) / r0)
def four_squares(k):
    for a in range(math.isqrt(k), -1, -1):
        for b in range(min(a, math.isqrt(k - a * a)), -1, -1):
            for c in range(min(b, math.isqrt(k - a * a - b * b)), -1, -1):
                d2 = k - a * a - b * b - c * c; d = math.isqrt(d2)
                if d * d == d2 and d <= c: return (a, b, c, d)
Nq = [Fr(t, DEN) for t in four_squares(k)]
def rat(v, den=10 ** 15): return [Fr(round(float(t) * den), den) for t in v]
def second_point(base, target):
    w_ = rat(np.array(target, float) - np.array([float(t) for t in base]))
    ww = sum(t * t for t in w_); nw = sum(base[i] * w_[i] for i in range(4)); t = -2 * nw / ww
    return [base[i] + t * w_[i] for i in range(4)]
# feasible extra-contact directions (max distance to the crux points <= 1 - 2e-4)
U = rng.normal(size=(400000, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True); Pc = math.sqrt(r0) * U
D = np.concatenate([np.sqrt(np.maximum((Pc[i:i + 20000] ** 2).sum(1)[:, None] + (X ** 2).sum(1)[None] - 2 * Pc[i:i + 20000] @ X.T, 0)).max(1) for i in range(0, len(Pc), 20000)])
F = U[D <= 1 - 2e-4]; marg = 1 - D[D <= 1 - 2e-4]
assert len(F) >= 2, 'no feasible directions'
# pick p4, p5: best margins, out-of-plane components not antipodal, mutual distance < 1
best = None
order = np.argsort(-marg)[:300]
for i in order:
    for j in order:
        if j <= i: continue
        a, b = F[i], F[j]
        if np.linalg.norm(math.sqrt(r0) * (a - b)) > 0.99: continue
        oa, ob = a[2:], b[2:]
        if np.linalg.norm(oa) < 0.2 or np.linalg.norm(ob) < 0.2: continue
        cosab = oa @ ob / (np.linalg.norm(oa) * np.linalg.norm(ob))
        if cosab < -0.5: continue
        sc_ = min(marg[i], marg[j])
        if best is None or sc_ > best[0]: best = (sc_, a, b)
assert best is not None, 'no pair'
u4, u5 = best[1], best[2]
# tilt: triangle contacts p_i' = sqrt(r0) normalize(p_i + c), c = -LAM*(u4 + u5)*sqrt(r0) projected out of the crux plane / (1 - 2 LAM)
v = LAM * math.sqrt(r0) * (u4 + u5); c = np.r_[0, 0, -v[2], -v[3]] / (1 - 2 * LAM)
targets = [math.sqrt(r0) * (X[i] + c) / np.linalg.norm(X[i] + c) for i in range(3)] + [math.sqrt(r0) * u4, math.sqrt(r0) * u5]
Pq = [second_point(Nq, sc * t) for t in targets]
assert all(sum(t * t for t in p) == R for p in Pq)
Y = X[3:] * sc * (1 - KAPPA); S = 2 ** 28; Yi = np.round(Y * S).astype(np.int64)
json.dump({'R': str(R), 'contacts': [[str(t) for t in p] for p in Pq], 'SCALE': S, 'points': Yi.tolist(), 'kappa': KAPPA, 'lam_target': LAM,
           'src': ['agents/cex4/out/tstar_r333_cert.json (crux points 3..45, contacts tilted) + two extra contacts', 'crux5ext.py']}, open(OUT, 'w'))
print(json.dumps({'out': OUT, 'feasible_dirs': int(len(F)), 'pair_margin': round(float(best[0]), 5), 'u4': np.round(u4, 4).tolist(), 'u5': np.round(u5, 4).tolist(), 'tilt_norm': float(np.linalg.norm(c))}))
