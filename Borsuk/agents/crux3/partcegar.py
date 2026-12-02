#!/usr/bin/env python3
"""partcegar.py (agent crux3): CEGAR design of a polyhedral 5-partition (K affine pieces per class) of a four-contact outer body.
Loop: optimise the smooth far-pair objective on the sample (as partopt.py) -> continuum check of every piece pair by multistart
SLSQP (seeded from the farthest sample pairs) -> add the witnesses of all violating pairs (distance >= TAU) to the sample -> repeat.
Rule: class(x) = argmax_k max_{p in k} (w_p.x + b_p). Usage: partcegar.py INST.json INIT.npz|COL.npy K TAU ROUNDS OUT.npz"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from scipy import sparse
inst = json.load(open(sys.argv[1])); INIT = sys.argv[2]; K = int(sys.argv[3]); TAU = float(sys.argv[4]); ROUNDS = int(sys.argv[5]); OUT = sys.argv[6]
P0 = np.array(inst['centers']); r = inst['r']; R = np.sqrt(r); rng = np.random.default_rng(1)
cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
NP = 5 * K; owner = np.repeat(np.arange(5), K)
def boundary(N):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s = np.full(N, R)
    for p in P0:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
    for n, c in cuts:
        dn = d @ n; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
    return d * s[:, None]
def body(v): return np.r_[r - v @ v, 1 - np.sum((P0 - v) ** 2, 1), [c - n @ v for n, c in cuts]]
X = np.vstack([boundary(5000), boundary(1000) * rng.uniform(0.6, 1.0, size=(1000, 1))])
def forward(th, Xa, T):
    W = th.reshape(NP, 5); L = Xa @ W.T; S = np.empty((len(Xa), 5)); Wt = []
    for k in range(5):
        Lk = L[:, owner == k] / T; m = Lk.max(1, keepdims=True); E = np.exp(Lk - m); Z = E.sum(1, keepdims=True)
        S[:, k] = T * (m[:, 0] + np.log(Z[:, 0])); Wt.append(E / Z)
    Sm = S / T; mm = Sm.max(1, keepdims=True); Ep = np.exp(Sm - mm); P = Ep / Ep.sum(1, keepdims=True)
    return P, Wt
def backward(gP, P, Wt, Xa, T):
    gS = (P * (gP - np.sum(gP * P, 1, keepdims=True))) / T
    gL = np.zeros((len(Xa), NP))
    for k in range(5): gL[:, owner == k] = gS[:, [k]] * Wt[k]
    return (gL.T @ Xa).ravel()
if INIT.endswith('.npz'):
    th = np.load(INIT)['th']
else:
    C = np.load(INIT); Xc, yc = C[:, :4], C[:, 4].astype(int); Xca = np.c_[Xc, np.ones(len(Xc))]; Y = np.eye(5)[yc]
    th = (rng.normal(size=(NP, 5)) * 0.01).ravel()
    def ce(th):
        P, Wt = forward(th, Xca, 0.05)
        return -np.mean(np.sum(Y * np.log(P + 1e-12), 1)), backward(-(Y / (P + 1e-12)) / len(Xca), P, Wt, Xca, 0.05)
    th = minimize(ce, th, jac=True, method='L-BFGS-B', options={'maxiter': 400}).x
def far_adj(X, tau):
    rows, cols = [], []; n = len(X); nn = np.sum(X * X, 1)
    for s0 in range(0, n, 2000):
        D2 = nn[s0:s0 + 2000, None] + nn[None] - 2 * X[s0:s0 + 2000] @ X.T
        a, b = np.nonzero(D2 >= tau * tau); rows.append(a + s0); cols.append(b)
    a = np.concatenate(rows); b = np.concatenate(cols)
    return sparse.coo_matrix((np.ones(len(a)), (a, b)), shape=(n, n)).tocsr()
def optimise(th, X, tau):
    Xa = np.c_[X, np.ones(len(X))]; A = far_adj(X, tau)
    for T in (0.02, 0.01, 0.005):
        def obj(th):
            P, Wt = forward(th, Xa, T); AP = A @ P
            return 0.5 * np.sum(P * AP) + 1e-5 * np.sum(th ** 2), backward(AP, P, Wt, Xa, T) + 2e-5 * th
        th = minimize(obj, th, jac=True, method='L-BFGS-B', options={'maxiter': 250}).x
    return th
def check(th, X, nst=8):
    W = th.reshape(NP, 5); piece = np.argmax(np.c_[X, np.ones(len(X))] @ W.T, 1); worst = {}; wit = []
    def cellc(v, p): L = W @ np.r_[v, 1.0]; return L[p] - np.delete(L, p)
    for k in range(5):
        pcs = [p for p in range(NP) if owner[p] == k]; best = 0.0
        for i, p in enumerate(pcs):
            for q in pcs[i:]:
                A = X[piece == p]; B = X[piece == q]
                if len(A) == 0 or len(B) == 0: continue
                cons = [{'type': 'ineq', 'fun': lambda z, p=p, q=q: np.r_[body(z[:4]), body(z[4:]), cellc(z[:4], p), cellc(z[4:], q)]}]
                DD = np.sum(A ** 2, 1)[:, None] + np.sum(B ** 2, 1)[None] - 2 * A @ B.T
                for t in np.argsort(DD.ravel())[::-1][:nst]:
                    a, b = divmod(int(t), len(B)); z0 = np.r_[A[a], B[b]] + rng.normal(size=8) * 0.003
                    res = minimize(lambda z: -np.sum((z[:4] - z[4:]) ** 2), z0, constraints=cons, method='SLSQP', options={'maxiter': 300, 'ftol': 1e-12})
                    if np.min(cons[0]['fun'](res.x)) > -1e-9:
                        dd = float(np.sqrt(-res.fun)); best = max(best, dd)
                        if dd >= TAU - 0.01: wit += [res.x[:4], res.x[4:]]
        worst[k] = best
    return worst, wit
t0 = time.time()
for rd in range(ROUNDS):
    th = optimise(th, X, TAU)
    worst, wit = check(th, X)
    mx = max(worst.values())
    print('round %d  samples %d  continuum class diams %s  max %.5f  witnesses %d  (%.0f s)' % (rd, len(X), np.round(list(worst.values()), 4).tolist(), mx, len(wit), time.time() - t0), flush=True)
    np.savez(OUT, th=th, K=K, owner=owner, tau=TAU, maxdiam=mx)
    if mx < TAU: print('DONE: all classes below TAU'); break
    W_ = np.array(wit)
    jit = W_[:, None, :] + rng.normal(size=(len(W_), 3, 4)) * 0.01
    jit = jit.reshape(-1, 4); jit = jit[[np.min(body(v)) >= 0 for v in jit]]
    X = np.vstack([X, W_, jit])
