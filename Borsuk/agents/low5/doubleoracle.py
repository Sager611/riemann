"""doubleoracle.py — how much room has a union bound with a CONFIGURATION-DEPENDENT rotation distribution μ? (agent low5; NUMERICAL)
Zero-sum game at one five-contact configuration: the rotation player picks μ on a pool of NROT Haar rotations (central simplex fans,
apex o); the adversary picks an admissible exact-unit-pair set X (stars + trees, as treeub5.py); payoff E_μ(X) = Σ_n μ_n #bad cells of
rotation n (bad = closed cell contains a unit pair). Double oracle: LP for μ against the current sets, weighted greedy best response.
v = min_μ max_X E_μ(X) (within the pool and the adversary's power); v < 1 means a μ-weighted union bound could work at this
configuration. Usage: doubleoracle.py CONF.json NROT ROUNDS STEPS seed [START.npz ...]"""
import sys, json, time, numpy as np
from scipy.optimize import linprog
J = json.load(open(sys.argv[1])); P = np.array(J['P'], float); r = float(J['r']); NROT, ROUNDS, STEPS, seed = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); MARG = 1e-6; t0 = time.time()
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
M = rng.normal(size=(NROT, 4, 4)); Qs, Rs = np.linalg.qr(M); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs)
def inc(Y):
    S = np.einsum('pd,nkd->npk', Y, DIRS); return S >= S.max(2, keepdims=True) - 1e-12      # (n, p, 5)
ICP = inc(P)
def badvec(X, owner):
    I = inc(X); bad = np.zeros((NROT, 5), bool)
    for j, q in enumerate(owner):
        if q >= 0: bad |= I[:, 5 + j, :] & I[:, q, :]
    return bad.sum(1).astype(float)
sys.path.insert(0, '.')
from fd import cells_diam2
from geom5 import fan_cells
QV = [V5 @ Q.T for Q in Qs]                      # fan directions of rotation n (rows: Q v_k)
def seed_pairs(mu, X, owner, INC, bad, top=40):
    """for the heaviest rotations, add an exact unit pair of Omega5 inside one closed cone (fan fails on Omega5), if compatible"""
    for n in np.argsort(-mu)[:top]:
        if mu[n] <= 0 or bad[n].any(): continue
        w_, xp, xm = cells_diam2(P, r, fan_cells(QV[n]), None, nstart=48, iters=60, seed=int(n))
        k = int(np.argmax(w_))
        EPS = 1e-5
        if w_[k] < 1.0 / (1 - EPS):
            print(json.dumps({'note': 'rotation works on Omega5 (strong eval)', 'n': int(n), 'value': round(float(w_[k]), 5)}), flush=True); continue
        x, y = (1 - EPS) * xp[k], (1 - EPS) * xm[k]                              # strictly inside Omega5, same cone (scaling to o)
        y = x + (y - x) / np.linalg.norm(y - x)                                   # unit pair on the segment (convexity)
        Xa = np.array(X)
        if x @ x > r - MARG or y @ y > r - MARG: continue
        if (((Xa - x) ** 2).sum(1) > 1 - MARG).any() or (((Xa - y) ** 2).sum(1) > 1 - MARG).any(): continue
        X.append(x); owner.append(-1); INC.append(inc(x[None])[:, 0, :])
        X.append(y); owner.append(len(X) - 2); INC.append(inc(y[None])[:, 0, :]); bad |= INC[-1] & INC[-2]
def adversary(mu, steps):
    """weighted greedy tree adversary (stars + point-point unit pairs) maximising sum_n mu_n #bad(n); seeded with unit pairs of
    Omega5 inside one cone of the heaviest rotations"""
    X = [p for p in P]; owner = []; INC = [ICP[:, a, :] for a in range(5)]; bad = np.zeros((NROT, 5), bool); w = mu[:, None]
    seed_pairs(mu, X, owner, INC, bad)
    for _ in range(steps):
        best = (1e-12, None, None)
        pars = list(range(5)) + (list(rng.choice(np.arange(5, len(X)), size=min(15, len(X) - 5), replace=False)) if len(X) > 5 else [])
        for par in pars:
            y = X[par]; ny = np.linalg.norm(y); c = (r - MARG - ny * ny - 1) / 2
            if c < -ny: continue
            wv = -y / ny; cmin = max(-c / ny, -1.0)
            cth = rng.uniform(cmin, 1, size=(600, 1)); Uc = rng.normal(size=(600, 4)); Uc -= (Uc @ wv)[:, None] * wv
            Uc /= np.linalg.norm(Uc, axis=1, keepdims=True); Uc = cth * wv + np.sqrt(np.maximum(1 - cth ** 2, 0)) * Uc; Zc = y + Uc
            Xa = np.array(X); ok = (Zc * Zc).sum(1) <= r - MARG; D2 = ((Zc[:, None] - Xa[None]) ** 2).sum(2); D2[:, par] = 0
            Zc = Zc[ok & (D2 <= 1 - MARG).all(1)]
            if len(Zc) == 0: continue
            g = np.zeros(len(Zc))
            for c0 in range(0, len(Zc), 200):
                IZ = inc(Zc[c0:c0 + 200]); nb = (IZ & INC[par][:, None, :]) & ~bad[:, None, :]
                g[c0:c0 + 200] = (nb * w[:, :, None]).sum((0, 2))
            k = int(np.argmax(g))
            if g[k] > best[0]: best = (float(g[k]), par, Zc[k])
        if best[1] is None: break
        par, z = best[1], best[2]; X.append(z); owner.append(par); INC.append(inc(z[None])[:, 0, :]); bad |= INC[-1] & INC[par]
    seed_pairs(mu, X, owner, INC, bad)
    return np.array(X), owner, float((bad.sum(1) * mu).sum())
pool = []
for f in sys.argv[6:]:
    Z = np.load(f); pool.append(badvec(Z['X'], [int(a) for a in Z['owner']]))
mu = np.full(NROT, 1 / NROT)
if not pool:
    X, ow, v = adversary(mu, STEPS); pool.append(badvec(X, ow))
hist = []
for it in range(ROUNDS):
    B = np.array(pool)                                              # (m, n)
    res = linprog(np.r_[np.zeros(NROT), 1.0], A_ub=np.c_[B, -np.ones(len(B))], b_ub=np.zeros(len(B)),
                  A_eq=np.r_[np.ones(NROT), 0.0][None], b_eq=[1.0], bounds=[(0, None)] * NROT + [(None, None)], method='highs')
    mu = np.maximum(res.x[:NROT], 0); mu /= mu.sum(); v_lp = float(res.x[-1])
    X, ow, v_adv = adversary(mu, STEPS); pool.append(badvec(X, ow))
    hist.append({'it': it, 'lp_value': round(v_lp, 4), 'adversary_value': round(v_adv, 4), 'support': int((mu > 1e-6).sum()), 'haar_E_of_new_set': round(float(pool[-1].mean()), 4), 'sec': round(time.time() - t0)})
    print(json.dumps(hist[-1]), flush=True)
print(json.dumps({'final': True, 'conf': sys.argv[1], 'r': r, 'lower_bound_v (adversary vs mu)': max(h['adversary_value'] for h in hist[-3:]), 'upper_bound_v (lp)': hist[-1]['lp_value'], 'sets': len(pool)}))
