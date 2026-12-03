"""kkm_atlas.py — blocking threshold of a finite atlas of frames with set-dependent offsets (agent open5). NUMERICAL (local optimisation).

Atlas rule: N frames V^1..V^N fixed by the contact configuration; after seeing K choose a frame i AND offsets b (cells C^i_s(b)).
By Theorem KKM (KKM.md) the atlas fails on K at level T iff K contains, for EVERY i, a 10-point blocking set of frame i (one far pair per
cell at a common b^i); so tau_atlas = sup{T : N blocking sets exist whose union (10N points) is admissible (pairwise <= 1, in Omega5)}.
Analytic Jacobians; SLSQP multi-start.  Usage: kkm_atlas.py CONF.json FRAMES(comma list) [NSTART] [SEED] [GAMMA] [OUT.json]"""
import numpy as np, sys, os, json, time
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from kkm_block import load, frame

def build(P, r, Vs, gamma=0.0, eps_in=1e-6):
    N = len(Vs); n = 10 * N; nb = 4 * N; nv = nb + 4 * n + 1
    iu, ju = np.triu_indices(n, 1)
    same = np.array([(i // 10 == j // 10) and (j % 10 == i % 10 + 5) for i, j in zip(iu, ju)])   # within-pair index (x_s, y_s)
    def split(z):
        B = np.zeros((N, 5)); B[:, 1:] = z[:nb].reshape(N, 4); X = z[nb:nb + 4 * n].reshape(n, 4); return B, X, z[-1]
    def fun(z): return -z[-1]
    def jfun(z): g = np.zeros(nv); g[-1] = -1; return g
    def cons(z):
        B, X, tau = split(z); out = []
        out.append(r - eps_in - (X ** 2).sum(1))
        out.append((1 - ((X[:, None, :] - P[None]) ** 2).sum(2)).ravel())
        for i in range(N):
            Xi = X[10 * i:10 * i + 10]; S = Xi @ Vs[i].T + B[i]; cell = np.r_[np.arange(5), np.arange(5)]
            own = S[np.arange(10), cell]; G = own[:, None] - S; G[np.arange(10), cell] = gamma
            out.append((G - gamma).ravel())
        D2 = ((X[iu] - X[ju]) ** 2).sum(1)
        out.append(1 - D2)
        out.append(D2[same] - tau * tau)
        return np.concatenate(out)
    def jcons(z):
        B, X, tau = split(z); rows = []
        def blank(): return np.zeros(nv)
        J = []
        # ball
        for k in range(n):
            g = blank(); g[nb + 4 * k: nb + 4 * k + 4] = -2 * X[k]; J.append(g)
        for k in range(n):
            for a in range(len(P)):   # (t4dep: len(P) instead of 5 -> contact-free use with P = empty)
                g = blank(); g[nb + 4 * k: nb + 4 * k + 4] = -2 * (X[k] - P[a]); J.append(g)
        for i in range(N):
            for kk in range(10):
                k = 10 * i + kk; s = kk % 5
                for t in range(5):
                    g = blank()
                    if t != s:
                        g[nb + 4 * k: nb + 4 * k + 4] = Vs[i][s] - Vs[i][t]
                        if s > 0: g[4 * i + s - 1] += 1
                        if t > 0: g[4 * i + t - 1] -= 1
                    J.append(g)
        Jp = np.zeros((len(iu), nv)); dif = X[iu] - X[ju]
        for q, (i, j) in enumerate(zip(iu, ju)):
            Jp[q, nb + 4 * i: nb + 4 * i + 4] = -2 * dif[q]; Jp[q, nb + 4 * j: nb + 4 * j + 4] = 2 * dif[q]
        Jt = -Jp[same].copy(); Jt[:, -1] = -2 * tau
        return np.vstack([np.array(J), Jp, Jt])
    return nv, nb, n, split, fun, jfun, cons, jcons

def start(P, r, Vs, rng):
    N = len(Vs); R = np.sqrt(r)
    Z = rng.normal(size=(40000, 4)); Z *= (R * rng.uniform(0.6, 1, 40000) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
    Z = Z[(((Z[:, None, :] - P[None]) ** 2).sum(2) <= 1).all(1)]
    # a common "core" region: restrict to a random ball of radius 0.5 (keeps the union compatible-ish)
    c = Z[rng.integers(len(Z))] * 0.3; Zc = Z[((Z - c) ** 2).sum(1) <= 0.5 ** 2 + 0.25]
    Bs, Xs = [], []
    for V in Vs:
        b0 = rng.normal(scale=0.05, size=5); b0[0] = 0; cl = np.argmax(Zc @ V.T + b0, 1); X0 = np.zeros((10, 4))
        for s in range(5):
            W = Zc[cl == s]
            if len(W) < 2: W = Z[np.argmax(Z @ V.T + b0, 1) == s]
            if len(W) < 2: return None
            i = rng.integers(len(W)); d = ((W - W[i]) ** 2).sum(1); j = int(np.argmax(np.where(d <= 1, d, -1)))
            X0[s], X0[s + 5] = W[i], W[j]
        Bs.append(b0[1:]); Xs.append(X0)
    return np.r_[np.concatenate(Bs), np.concatenate(Xs).ravel(), 0.3]

def greedy_start(P, r, Vs, rng, nst=6):
    from kkm_block import solve
    fixed = np.zeros((0, 4)); Bs, Xs = [], []
    for V in Vs:
        tau, b, X = solve(P, r, V, rng, nst, maxiter=300, fixed=fixed)
        if X is None: return None
        Bs.append(b[1:]); Xs.append(X); fixed = np.vstack([fixed, X])
    return np.r_[np.concatenate(Bs), np.concatenate(Xs).ravel(), 0.3]

def run(P, r, Vs, rng, nstart=8, gamma=0.0, maxiter=300):
    nv, nb, n, split, fun, jfun, cons, jcons = build(P, r, Vs, gamma)
    best = (-1, None, None)
    for st in range(nstart):
        z0 = greedy_start(P, r, Vs, rng) if st % 2 == 0 else start(P, r, Vs, rng)
        if z0 is None: continue
        res = minimize(fun, z0, jac=jfun, method='SLSQP', constraints=[{'type': 'ineq', 'fun': cons, 'jac': jcons}],
                       options={'maxiter': maxiter, 'ftol': 1e-10})
        z = res.x
        if cons(z).min() > -1e-7 and z[-1] > best[0]:
            B, X, tau = split(z); best = (float(tau), B, X)
    return best

if __name__ == '__main__':
    P, r = load(sys.argv[1]); kinds = sys.argv[2].split(',')
    ns = int(sys.argv[3]) if len(sys.argv) > 3 else 8; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    gam = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
    Vs = [frame(P, k) for k in kinds]; t0 = time.time()
    tau, B, X = run(P, r, Vs, np.random.default_rng(seed), ns, gam)
    if len(sys.argv) > 6 and X is not None:
        json.dump({'conf': sys.argv[1], 'frames': kinds, 'gamma': gam, 'tau': tau, 'B': B.tolist(), 'X': X.tolist(),
                   'V': [V.tolist() for V in Vs]}, open(sys.argv[6], 'w'))
    print(json.dumps({'conf': sys.argv[1], 'r': round(r, 5), 'frames': kinds, 'gamma': gam, 'tau': round(tau, 5), 'nstart': ns,
                      'sec': round(time.time() - t0, 1)}), flush=True)
