#!/usr/bin/env python3
"""partopt.py (agent crux3): differentiable design of a polyhedral 5-partition of a four-contact outer body.
Classifier: class k has K affine pieces L_p(x) = w_p.x + b_p; score s_k = T1*logsumexp(L_p/T1, p in k); probs P = softmax(s/T2).
Objective: sum over sample pairs (i,j) with |x_i - x_j| >= tau of sum_k P_ik P_jk  (expected far pairs inside a class) + reg.
Hard rule: class(x) = argmax_k max_{p in k} L_p(x)  -> cells are convex polytopes (one per piece) intersected with the body.
Init: fit to a given colouring (cross-entropy).  Usage: partopt.py INST.json COL.npy K NSAMP OUT.npz [taus]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
from scipy import sparse
inst = json.load(open(sys.argv[1])); C = np.load(sys.argv[2]); K = int(sys.argv[3]); NS = int(sys.argv[4]); OUT = sys.argv[5]
taus = [float(t) for t in sys.argv[6].split(',')] if len(sys.argv) > 6 else [1.02, 1.0, 0.99, 0.98]
P0 = np.array(inst['centers']); r = inst['r']; R = np.sqrt(r); rng = np.random.default_rng(0)
cuts = [(np.array(c[:4], float), float(c[4])) for c in inst.get('cuts', [])]
def boundary(N):
    d = rng.normal(size=(N, 4)); d /= np.linalg.norm(d, axis=1, keepdims=True); s = np.full(N, R)
    for p in P0:
        dp = d @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
    for n, c in cuts:
        dn = d @ n; pos = dn > 1e-12; s[pos] = np.minimum(s[pos], c / dn[pos])
    return d * s[:, None]
# sample: boundary points (dominant for diameters) + some interior
X = np.vstack([boundary(NS), boundary(NS // 4) * rng.uniform(0.6, 1.0, size=(NS // 4, 1))])
Xc, yc = C[:, :4], C[:, 4].astype(int)
N = len(X); Xa = np.c_[X, np.ones(N)]
G = X @ X.T; nn = np.diag(G); D2 = nn[:, None] + nn[None] - 2 * G
print('samples', N, flush=True)
NP = 5 * K; owner = np.repeat(np.arange(5), K)
def unpack(th): return th.reshape(NP, 5)
def forward(th, Xa, T1=0.02, T2=0.02):
    W = unpack(th); L = Xa @ W.T                                   # N x NP
    S = np.empty((len(Xa), 5)); Wt = []
    for k in range(5):
        Lk = L[:, owner == k] / T1; m = Lk.max(1, keepdims=True); E = np.exp(Lk - m); Z = E.sum(1, keepdims=True)
        S[:, k] = T1 * (m[:, 0] + np.log(Z[:, 0])); Wt.append(E / Z)
    Sm = S / T2; mm = Sm.max(1, keepdims=True); Ep = np.exp(Sm - mm); P = Ep / Ep.sum(1, keepdims=True)
    return L, S, Wt, P
def backward(gP, P, Wt, Xa, T2=0.02):
    # dP/dS (softmax / T2)
    gS = (P * (gP - np.sum(gP * P, 1, keepdims=True))) / T2
    gL = np.zeros((len(Xa), NP))
    for k in range(5): gL[:, owner == k] = gS[:, [k]] * Wt[k]
    return (gL.T @ Xa).ravel()
# init: fit to the colouring by cross-entropy (pieces of a class start as small perturbations of each other)
Xca = np.c_[Xc, np.ones(len(Xc))]; Y = np.eye(5)[yc]
th = (rng.normal(size=(NP, 5)) * 0.01).ravel()
def ce(th):
    L, S, Wt, P = forward(th, Xca, 0.05, 0.05)
    f = -np.mean(np.sum(Y * np.log(P + 1e-12), 1)) + 1e-4 * np.sum(th ** 2)
    gP = -(Y / (P + 1e-12)) / len(Xca)
    return f, backward(gP, P, Wt, Xca, 0.05) + 2e-4 * th
res = minimize(ce, th, jac=True, method='L-BFGS-B', options={'maxiter': 400})
th = res.x
def hard(th, Xa):
    L = Xa @ unpack(th).T; return owner[np.argmax(L, 1)]
def class_diams(th):
    lab = hard(th, Xa); out = []
    for k in range(5):
        m = lab == k
        out.append(float(np.sqrt(D2[np.ix_(m, m)].max())) if m.sum() > 1 else 0.0)
    return out
print('init fit acc on colouring %.3f' % np.mean(hard(th, Xca) == yc), 'sample class diams', np.round(class_diams(th), 4).tolist(), flush=True)
for tau in taus:
    iu = np.triu_indices(N, 1); m = D2[iu] >= tau * tau
    A = sparse.coo_matrix((np.ones(m.sum()), (iu[0][m], iu[1][m])), shape=(N, N)).tocsr(); A = A + A.T
    for T in (0.03, 0.015, 0.008):
        def obj(th):
            L, S, Wt, P = forward(th, Xa, T, T)
            AP = A @ P; f = 0.5 * np.sum(P * AP)
            return f + 1e-5 * np.sum(th ** 2), backward(AP, P, Wt, Xa, T) + 2e-5 * th
        res = minimize(obj, th, jac=True, method='L-BFGS-B', options={'maxiter': 300})
        th = res.x
    print('tau %.3f far pairs %d obj %.3f sample class diams %s' % (tau, m.sum(), res.fun, np.round(class_diams(th), 4).tolist()), flush=True)
    np.savez(OUT, th=th, K=K, owner=owner, tau=tau)
