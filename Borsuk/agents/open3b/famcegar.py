"""famcegar.py - CEGAR for a DESIGNED finite family of central fans (open3b, Lemma FF): adversary = NLP search for a blocking
configuration (greedy init + SLSQP), defender = best central fan for the found configuration (random rotations + Nelder-Mead).
Stops when the adversary fails NSTART times in a row (heuristically unblockable family) or the defender fails (fan barrier).
Usage: famcegar.py T NSTART ITERS SEED"""
import sys, time; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from scipy.linalg import expm
T, NST, ITERS, seed = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed); R = c3b.R; P = c3b.P; t0 = time.time()
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
iu4 = np.triu_indices(4, 1)
def rot(p):
    A = np.zeros((4, 4)); A[iu4] = p; return expm(A - A.T)
def haar(n):
    M_ = rng.normal(size=(n, 4, 4)); Qs, Rs = np.linalg.qr(M_); return Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
def nlp(fans, cells, z0):
    M = len(fans); n = 2 * M; iu = np.triu_indices(n, 1)
    def unpack(v): return v[:-1].reshape(n, 4), v[-1]
    def far(v):
        z, t = unpack(v); return np.sum((z[0::2] - z[1::2]) ** 2, 1) - t
    def comp(v):
        z, t = unpack(v); D2 = np.sum((z[:, None] - z[None]) ** 2, -1); return 1 - D2[iu]
    def cont(v):
        z, t = unpack(v); return np.r_[1 - np.sum((z[:, None] - P[None]) ** 2, -1).ravel(), R * R - np.sum(z * z, 1)]
    def cell(v):
        z, t = unpack(v); out = []
        for m in range(M):
            D = fans[m]; k = cells[m]; G = (D[k] - D[np.arange(5) != k]).T
            out.append(z[2 * m] @ G); out.append(z[2 * m + 1] @ G)
        return np.concatenate(out)
    cons = [{'type': 'ineq', 'fun': f} for f in (far, comp, cont, cell)]
    r = minimize(lambda v: -v[-1], np.r_[z0.ravel(), 0.5], method='SLSQP', constraints=cons, options={'maxiter': 300, 'ftol': 1e-11})
    z, t = unpack(r.x)
    ok = np.all(comp(r.x) >= -1e-7) and np.all(cont(r.x) >= -1e-7) and np.all(cell(r.x) >= -1e-7)
    return (np.sqrt(max(t, 0)) if ok else 0.0), z
def greedy_init(fans):
    M = len(fans); placed = [p for p in P]; cells = np.zeros(M, int); z0 = [None] * (2 * M)
    for m in rng.permutation(M):
        D = fans[m]
        Y = rng.normal(size=(3000, 4)); Y /= np.linalg.norm(Y, axis=1, keepdims=True); Y *= R * rng.uniform(0.88, 1, (3000, 1)) ** 0.5
        Y = Y[np.all(np.sum((Y[:, None] - P[None]) ** 2, -1) <= 1, 1)]
        cl = np.argmax(Y @ D.T, 1); Pl = np.array(placed)
        pen = np.sum(np.maximum(np.sqrt(np.sum((Y[:, None] - Pl[None]) ** 2, -1)) - 1, 0), 1)
        best = (np.inf, None)
        for k in range(5):
            Yk = Y[cl == k]; pk = pen[cl == k]
            if len(Yk) < 2: continue
            o = np.argsort(pk)[:300]; Yk, pk = Yk[o], pk[o]
            Dm = np.sqrt(np.sum((Yk[:, None] - Yk[None]) ** 2, -1)); ok = (Dm >= min(T, 0.95)) & (Dm <= 1)
            if not ok.any(): continue
            tot = np.where(ok, pk[:, None] + pk[None, :], np.inf); i, j = np.unravel_index(np.argmin(tot), tot.shape)
            if tot[i, j] < best[0]: best = (tot[i, j], (k, Yk[i], Yk[j]))
        if best[1] is None: return None
        k, a, b = best[1]; cells[m] = k; z0[2 * m] = a; z0[2 * m + 1] = b; placed += [a, b]
    return cells, np.array(z0)
def fan_value(X, D):
    C = np.argmax(X @ D.T, 1); Dm = np.sqrt(c3b.dist2(X)); w = 0.0
    for k in range(5):
        I = np.flatnonzero(C == k)
        if len(I) > 1: w = max(w, Dm[np.ix_(I, I)].max())
    return w
def best_fan(X):
    Qs = haar(4000); vals = np.array([fan_value(X, V5 @ Q.T) for Q in Qs]); o = np.argsort(vals); best = (vals[o[0]], Qs[o[0]])
    for k in o[:5]:
        Q0 = Qs[k]; r = minimize(lambda p: fan_value(X, V5 @ (Q0 @ rot(p)).T), np.zeros(6), method='Nelder-Mead', options={'maxiter': 800, 'initial_simplex': np.vstack([np.zeros(6), 0.05 * np.eye(6)])})
        if r.fun < best[0]: best = (r.fun, Q0 @ rot(r.x))
    return best
fans = []
while len(fans) < 1:
    Q = haar(1)[0]; D = V5 @ Q.T
    if len(set(np.argmax(P @ D.T, 1).tolist())) == 3: fans.append(D)
for it in range(ITERS):
    found = None; bestv = 0
    for s in range(NST):
        gi = greedy_init(fans)
        if gi is None: continue
        v, z = nlp(fans, *gi)
        bestv = max(bestv, v)
        if v >= T: found = z; break
    if found is None:
        print(f'iter {it}: ADVERSARY FAILED on {len(fans)} fans (best {bestv:.4f} < {T}) after {NST} starts; {time.time()-t0:.0f}s', flush=True)
        np.save(f'Borsuk/agents/open3b/out/famcegar_T{T}_s{seed}.npy', np.array(fans)); break
    X = np.vstack([P, found]); val, Q = best_fan(X)
    print(f'iter {it}: blocking config of {len(found)} pts for {len(fans)} fans; defender best fan {val:.4f}; {time.time()-t0:.0f}s', flush=True)
    if val >= T: print('DEFENDER FAILED: fan barrier candidate'); np.save(f'Borsuk/agents/open3b/out/famcegar_barrier_s{seed}.npy', X); break
    fans.append(V5 @ Q.T)
np.save(f'Borsuk/agents/open3b/out/famcegar_T{T}_s{seed}.npy', np.array(fans))

