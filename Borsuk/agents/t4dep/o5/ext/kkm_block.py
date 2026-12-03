"""kkm_block.py — blocking threshold of fixed-frame rules with K-dependent offsets (agent open5). NUMERICAL (local optimisation).

Theorem KKM (KKM.md): for a fixed frame v_0..v_4 (cells C_s(b) = {x : <x, v_s> + b_s >= <x, v_t> + b_t for all t}, closed) and a compact
K, every offset vector b leaves a pair of K at distance >= T inside one cell  <=>  ONE offset vector b* puts such a pair into ALL FIVE
cells. Hence the rule "frame fixed, offsets chosen after seeing K" has margin T on every admissible K of a contact configuration iff
no 10 points x_s, y_s in Omega5 (pairwise <= 1, |x_s - y_s| >= T, x_s, y_s in C_s(b*)) exist.
tau(frame, config) := sup of such T over (b*, 10 points) — computed here by multi-start SLSQP (a lower bound on the true sup).
Frames: 'pow' (v_t = p_t: power diagrams of the contacts), 'anti' (v_t = -p_t), 'rot:<seed>' (regular simplex fan, random rotation),
'al' (regular fan Procrustes-aligned to the contacts).
Usage: kkm_block.py CONF.json FRAME [NSTART] [SEED]"""
import numpy as np, sys, os, json, time, itertools
from fractions import Fraction as Fr
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from geom5 import simplex_dirs, rand_rot

def load(path):
    J = json.load(open(path))
    if 'contacts' in J:
        return np.array([[float(Fr(t)) for t in p] for p in J['contacts']]), float(Fr(J['R']))
    return np.array(J['P'], float), float(J['r'])

def frame(P, kind, J=None):
    if kind == 'given': return np.array(J['V'], float)
    if kind == 'pow': return P.copy()
    if kind == 'anti': return -P.copy()
    U = simplex_dirs()
    if kind == 'al':
        Ph = P / np.linalg.norm(P, axis=1, keepdims=True)
        M = U.T @ Ph; A, _, Bt = np.linalg.svd(M); Q = A @ Bt          # Q minimises |U Q - Ph|
        return U @ Q
    if kind.startswith('rot:'):
        return U @ rand_rot(np.random.default_rng(int(kind[4:])))
    if kind.startswith('sym:'):            # sym:SEED:PERM  -> h(U Q) with h the linear map sending p_a to p_perm[a] (needs a symmetric configuration)
        _, sd, pm = kind.split(':'); perm = [int(c) for c in pm]
        V = U @ rand_rot(np.random.default_rng(int(sd)))
        h = np.linalg.lstsq(P, P[perm], rcond=None)[0].T          # h p_a = p_perm[a]  (P h^T = P[perm])
        assert np.allclose(P @ h.T, P[perm], atol=1e-9) and np.allclose(h @ h.T, np.eye(4), atol=1e-9), 'not a symmetry'
        return V @ h.T
    raise ValueError(kind)

PAIRS = [(i, j) for i in range(10) for j in range(i + 1, 10) if not (j == i + 5 and i < 5)]   # cross pairs (point k<5 is x_k, k+5 is y_k)

def solve(P, r, V, rng, nstart=20, maxiter=400, gamma=0.0, eps_in=0.0, slack=0.0, fixed=None):
    """maximise tau over z = (b[1:5], X (10x4), tau). Returns best tau, b, X."""
    n = 10
    def unpack(z):
        b = np.r_[0.0, z[:4]]; X = z[4:44].reshape(10, 4); return b, X, z[44]
    def cons(z):
        b, X, tau = unpack(z)
        out = []
        out.append(r - eps_in - (X ** 2).sum(1))                          # in ball (strictly, by eps_in)
        out.append((1 - slack - ((X[:, None, :] - P[None]) ** 2).sum(2)).ravel())  # within 1 (- slack) of contacts
        S = X @ V.T + b                                                   # scores (10 x 5)
        cell = np.r_[np.arange(5), np.arange(5)]
        own = S[np.arange(10), cell]
        G = own[:, None] - S; G[np.arange(10), cell] = gamma
        out.append((G - gamma).ravel())                                   # own score >= every other score + gamma
        D2 = ((X[:, None, :] - X[None]) ** 2).sum(2)
        out.append(np.array([1 - (0 if j == i + 5 else slack) - D2[i, j] for i, j in PAIRS]))  # compatibility (cross pairs <= 1 - slack)
        out.append(np.array([D2[k, k + 5] - tau * tau for k in range(5)]))
        if fixed is not None and len(fixed):
            out.append((1 - ((X[:, None, :] - fixed[None]) ** 2).sum(2)).ravel())   # compatible with fixed points
        out.append(np.array([1 - D2[k, k + 5] for k in range(5)]))
        return np.concatenate(out)
    best = (-1, None, None)
    R = np.sqrt(r)
    for st in range(nstart):
        # start: random offsets; for each cell a random pair of points of Omega5 in that cell (rejection sampling)
        b0 = rng.normal(scale=0.05, size=5); b0[0] = 0
        Z = rng.normal(size=(20000, 4)); Z *= (R * rng.uniform(0.7, 1, 20000) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
        ok = (((Z[:, None, :] - P[None]) ** 2).sum(2) <= 1).all(1); Z = Z[ok]
        cl = np.argmax(Z @ V.T + b0, 1); X0 = np.zeros((10, 4)); good = True
        for s in range(5):
            W = Z[cl == s]
            if len(W) < 2: good = False; break
            i = rng.integers(len(W)); d = ((W - W[i]) ** 2).sum(1); j = int(np.argmax(np.where(d <= 1, d, -1)))
            X0[s], X0[s + 5] = W[i], W[j]
        if not good: continue
        z0 = np.r_[b0[1:], X0.ravel(), 0.5]
        res = minimize(lambda z: -z[44], z0, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons}],
                       options={'maxiter': maxiter, 'ftol': 1e-10})
        z = res.x; c = cons(z)
        if c.min() > -1e-7 and z[44] > best[0]:
            best = (float(z[44]), *unpack(z)[:2])
    return best

if __name__ == '__main__':
    conf, kind = sys.argv[1], sys.argv[2]
    ns = int(sys.argv[3]) if len(sys.argv) > 3 else 20; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    gam = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
    slk = float(os.environ.get('KKM_SLACK', '0'))
    P, r = load(conf); V = frame(P, kind, json.load(open(conf)) if kind == 'given' else None); t0 = time.time()
    tau, b, X = solve(P, r, V, np.random.default_rng(seed), ns, gamma=gam, eps_in=1e-6, slack=slk)
    if len(sys.argv) > 6 and X is not None:
        json.dump({'conf': conf, 'frame': kind, 'gamma': gam, 'tau': tau, 'b': b.tolist(), 'X': X.tolist(), 'V': V.tolist()}, open(sys.argv[6], 'w'))
    print(json.dumps({'conf': conf, 'r': round(r, 5), 'frame': kind, 'gamma': gam, 'tau': round(tau, 5), 'nstart': ns, 'sec': round(time.time() - t0, 1),
                      'b': None if b is None else np.round(b, 5).tolist(),
                      'X': None if X is None else np.round(X, 6).tolist()}), flush=True)
