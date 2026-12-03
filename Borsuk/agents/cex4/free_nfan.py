#!/usr/bin/env python3
"""cex4: do 'free normal fans' (O_k = N°_ε*(T_k(Q)), Q Haar in O(4), no contact caps — antipodal-free since diam T_k + 2ε* < 180°) survive
C15*?  For each Q: a forced cell (vertices W(x): x̂ for sphere points, x − z for unit pairs) certainly misfits if for every k some vertex
has d(u, T_k(Q)) >= ε* (sound); report the fraction of Q with no certified misfit (an UPPER bound on the fraction of usable Q), and the
same with hull samples (approximate).  Usage: free_nfan.py SET.npy r NQ SEED"""
import sys, itertools, numpy as np
f, r_, NQ, SEED = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); rng = np.random.default_rng(SEED)
X = np.load(f)[:, :4]; n = len(X); D2 = ((X[:, None] - X[None]) ** 2).sum(2); nx = (X * X).sum(1); TOL = 1e-9
W = []
for i in range(n):
    w = []
    if abs(nx[i] - r_) < TOL: w.append(X[i] / np.sqrt(nx[i]))
    for j in np.flatnonzero(np.abs(D2[i] - 1) < TOL): w.append((X[i] - X[j]) / np.linalg.norm(X[i] - X[j]))
    W.append(np.array(w))
CE = np.sqrt(5 / 6)
s5 = np.sqrt(5); V0 = np.vstack([s5 / 2 * np.eye(4) + (1 - s5) / 8, -0.5 * np.ones((1, 4))])
SUBS = [S for k in range(1, 5) for S in itertools.combinations(range(4), k)]
def pnorm(V, k, U):
    G = -np.delete(V, k, 0); best = np.zeros(len(U)); done = (U @ G.T <= 1e-14).all(1)
    for S in SUBS:
        GS = G[list(S)]; lam = U @ np.linalg.solve(GS @ GS.T, GS).T; Pr = lam @ GS; Rr = U - Pr
        oth = [j for j in range(4) if j not in S]; ok = (lam >= -1e-12).all(1) & ~done
        if oth: ok &= (Rr @ G[oth].T <= 1e-10).all(1)
        best[ok] = np.linalg.norm(Pr[ok], axis=1); done |= ok
    return best
def hull(Wx, ns=60):
    if len(Wx) == 1: return Wx
    L = rng.dirichlet(np.full(len(Wx), 0.4), size=ns) @ Wx; L = np.vstack([Wx, L]); return L / np.linalg.norm(L, axis=1, keepdims=True)
H = [hull(w) for w in W]
good_v = good_h = 0
for t in range(NQ):
    Qh, Rh = np.linalg.qr(rng.normal(size=(4, 4))); Q = Qh * np.sign(np.diag(Rh)); V = V0 @ Q.T
    mis_v = mis_h = False
    for i in range(n):
        if len(W[i]) == 0: continue
        outs_v = [(pnorm(V, k, W[i]) <= CE - 1e-12).any() for k in range(5)]
        if all(outs_v): mis_v = True
        outs_h = [(pnorm(V, k, H[i]) <= CE - 1e-12).any() for k in range(5)]
        if all(outs_h): mis_h = True
        if mis_v and mis_h: break
    good_v += not mis_v; good_h += not mis_h
print('%s: fraction of Haar Q with no misfit cell: vertex test (upper bound) %.4f ; hull-sample test (approx.) %.4f  (%d frames)' % (f.split('/')[-1], good_v / NQ, good_h / NQ, NQ))
