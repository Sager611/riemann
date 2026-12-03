"""rotblock.py — KKM blocking threshold tau(V, p) for a FIXED configuration p and an arbitrary fixed frame V (offsets per K), and a
rotation sweep V = Q U over Haar-random Q in O(4) (agent open5b). NUMERICAL (multi-start SLSQP, analytic Jacobians; tau is a lower bound).
Usage: rotblock.py SOL_OR_CONF.json NROT NSTART SEED OUT.jsonl [GAMMA]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import U, PAIRS

NB = 45   # b1..b4 (4), X (40), T (1)
def ineq_f(z, P, V, r, gam, slack, eps_in):
    b = np.r_[0.0, z[:4]]; X = z[4:44].reshape(10, 4); T = z[44]
    o = [r - eps_in - (X ** 2).sum(1), (1 - slack - ((X[:, None, :] - P[None]) ** 2).sum(2)).ravel()]
    S = X @ V.T + b; cell = np.r_[np.arange(5), np.arange(5)]
    G = S[np.arange(10), cell][:, None] - S - gam; mask = np.ones((10, 5), bool); mask[np.arange(10), cell] = False
    o.append(G[mask])
    o.append(np.array([1 - slack - ((X[i] - X[j]) ** 2).sum() for i, j in PAIRS]))
    dd = ((X[:5] - X[5:]) ** 2).sum(1)
    o.append(dd - T * T); o.append(1 - dd)
    return np.concatenate(o)
def ineq_j(z, P, V, r, gam, slack, eps_in):
    b = np.r_[0.0, z[:4]]; X = z[4:44].reshape(10, 4); T = z[44]
    rows = []
    for i in range(10):
        v = np.zeros(NB); v[4 + 4 * i:8 + 4 * i] = -2 * X[i]; rows.append(v)
    for i in range(10):
        for t in range(5):
            v = np.zeros(NB); v[4 + 4 * i:8 + 4 * i] = -2 * (X[i] - P[t]); rows.append(v)
    for i in range(10):
        s = i % 5
        for t in range(5):
            if t == s: continue
            v = np.zeros(NB); v[4 + 4 * i:8 + 4 * i] = V[s] - V[t]
            if s >= 1: v[s - 1] += 1
            if t >= 1: v[t - 1] -= 1
            rows.append(v)
    for i, j in PAIRS:
        v = np.zeros(NB); d = X[i] - X[j]; v[4 + 4 * i:8 + 4 * i] = -2 * d; v[4 + 4 * j:8 + 4 * j] = 2 * d; rows.append(v)
    for k in range(5):
        v = np.zeros(NB); d = X[k] - X[k + 5]; v[4 + 4 * k:8 + 4 * k] = 2 * d; v[4 + 4 * (k + 5):8 + 4 * (k + 5)] = -2 * d; v[44] = -2 * T; rows.append(v)
    for k in range(5):
        v = np.zeros(NB); d = X[k] - X[k + 5]; v[4 + 4 * k:8 + 4 * k] = -2 * d; v[4 + 4 * (k + 5):8 + 4 * (k + 5)] = 2 * d; rows.append(v)
    return np.array(rows)

def sample_omega(rng, P, r, n=20000):
    R = np.sqrt(r)
    Z = rng.normal(size=(n, 4)); Z *= (R * rng.uniform(0.5, 1, n) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
    return Z[(((Z[:, None, :] - P[None]) ** 2).sum(2) <= 1).all(1)]

def tau(P, V, r, rng, nstart=12, gam=2e-4, slack=1e-7, eps_in=1e-6, stop=1 - 1e-9, Z=None):
    if Z is None: Z = sample_omega(rng, P, r)
    best = (-1.0, None)
    args = (P, V, r, gam, slack, eps_in)
    for st in range(nstart):
        b0 = np.r_[0.0, rng.normal(scale=0.03, size=4)]
        cl = np.argmax(Z @ V.T + b0, 1); X0 = np.zeros((10, 4)); good = True
        for s in range(5):
            W = Z[cl == s]
            if len(W) < 2: good = False; break
            i = rng.integers(len(W)); d = ((W - W[i]) ** 2).sum(1); j = int(np.argmax(np.where(d <= 1, d, -1)))
            X0[s], X0[s + 5] = W[i], W[j]
        if not good: continue
        z0 = np.r_[b0[1:], X0.ravel(), 0.5]
        res = minimize(lambda z: -z[44], z0, jac=lambda z: np.r_[np.zeros(44), -1.0], method='SLSQP',
                       constraints=[{'type': 'ineq', 'fun': ineq_f, 'jac': ineq_j, 'args': args}], options={'maxiter': 400, 'ftol': 1e-12})
        z = res.x
        if ineq_f(z, *args).min() > -1e-8 and z[44] > best[0]:
            best = (float(z[44]), z)
            if best[0] >= stop: break
    return best

def haar(rng, det=None):
    M = rng.normal(size=(4, 4)); Q, R = np.linalg.qr(M); Q = Q * np.sign(np.diag(R))
    if det is not None and np.sign(np.linalg.det(Q)) != det: Q[:, 0] = -Q[:, 0]
    return Q

def load_conf(path):
    D = json.load(open(path))
    if 'P' in D: return np.array(D['P'], float), float(D['r'])
    raise ValueError('need P, r')

if __name__ == '__main__':
    P, r = load_conf(sys.argv[1]); nrot, ns, seed, out = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    gam = float(sys.argv[6]) if len(sys.argv) > 6 else 2e-4
    rng = np.random.default_rng(seed); Z = sample_omega(rng, P, r, 40000); t0 = time.time()
    f = open(out, 'w')
    t_al = tau(P, U, r, rng, ns, gam, Z=Z)[0]
    f.write(json.dumps({'frame': 'aligned', 'tau': t_al}) + '\n'); f.flush()
    for k in range(nrot):
        Q = haar(rng); V = U @ Q.T          # rows Q u_t
        tv, z = tau(P, V, r, rng, ns, gam, Z=Z)
        f.write(json.dumps({'k': k, 'tau': round(tv, 6), 'Q': Q.round(8).tolist(), 'sec': round(time.time() - t0, 1)}) + '\n'); f.flush()
    f.close()

