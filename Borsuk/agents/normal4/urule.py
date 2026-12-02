# urule.py -- the U-family rule on finite crux sets: find a rotation Q with every partner-hull cell inside some U_k(Q)
# U_k = {x : d(x,T_k) < d(-x,T_k)} = {x : |Proj_{cone T_k}(x)| > |Proj_{cone T_k}(-x)|}
import numpy as np, itertools, sys
E5 = np.eye(5) - 1/5; U_,S_,Vt_ = np.linalg.svd(E5); V = U_[:,:4]*np.sqrt(S_[:4]); V /= np.linalg.norm(V,axis=1,keepdims=True)
GEN = [np.array([V[m] for m in range(5) if m != k]) for k in range(5)]  # rows = generators of cone T_k
SUBS = [s for r_ in range(1,5) for s in itertools.combinations(range(4), r_)]
PRE = []
for k in range(5):
    G = GEN[k]; lst=[]
    for s in SUBS:
        Gs = G[list(s)]            # |s| x 4
        M = np.linalg.inv(Gs@Gs.T) @ Gs   # lambda = M x
        lst.append((s, M, Gs))
    PRE.append(lst)
def proj_norm(X, k):
    # |projection of rows of X onto cone(GEN[k])|, vectorised over X (N x 4)
    G = GEN[k]; N = len(X); best = np.zeros(N); done = np.zeros(N, bool)
    dots = X @ G.T  # N x 4
    done |= np.all(dots <= 1e-14, 1)   # projection 0
    for (s, M, Gs) in PRE[k]:
        lam = X @ M.T                  # N x |s|
        P = lam @ Gs                   # N x 4
        R = X - P
        ok = np.all(lam >= -1e-12, 1) & np.all(R @ G.T <= 1e-10, 1) & ~done
        best[ok] = np.linalg.norm(P[ok], axis=1); done |= ok
    return best
def in_U(X, k): return proj_norm(X, k) > proj_norm(-X, k) + 1e-12
def cell_samples(gens, rng, n=40):
    gens = np.asarray(gens)
    if len(gens) == 1: return gens
    W = rng.dirichlet(np.ones(len(gens))*0.5, size=n); P = W @ gens
    P = np.vstack([gens, P]); return P/np.linalg.norm(P,axis=1,keepdims=True)
def haar(rng):
    A = rng.normal(size=(4,4)); Q, Rm = np.linalg.qr(A); Q = Q*np.sign(np.diag(Rm)); return Q
def cells_of(X, r=1/3, tol=1e-9):
    D2 = ((X[:,None,:]-X[None])**2).sum(-1)
    cells = []
    for i in range(len(X)):
        js = np.where(np.abs(D2[i]-1) < tol)[0]
        g = [X[i]-X[j] for j in js]
        if abs(X[i]@X[i]-r) < tol: g.append(X[i]/np.linalg.norm(X[i]))
        if len(g) >= 2: cells.append((i, np.array(g)/np.linalg.norm(g,axis=1,keepdims=True)))
    return cells
def score(Q, cs):
    # number of cells fitting no U_k(Q); cell points x are tested as Q^T x
    bad = 0; fitk = []
    for (i, S) in cs:
        Y = S @ Q   # rows: Q^T x
        ks = [k for k in range(5) if in_U(Y, k).all()]
        if not ks: bad += 1
        fitk.append(ks)
    return bad, fitk
if __name__ == '__main__':
    rng = np.random.default_rng(1)
    X = np.load(sys.argv[1]); ntry = int(sys.argv[2]) if len(sys.argv)>2 else 300
    cells = cells_of(X)
    cs = [(i, cell_samples(g, rng)) for i, g in cells]
    print('points', len(X), 'non-singleton cells', len(cs), flush=True)
    best = (10**9, None)
    for t in range(ntry):
        Q = haar(rng); b, _ = score(Q, cs)
        if b < best[0]: best = (b, Q)
        if b == 0: break
    print('random rotations: best #bad cells =', best[0], 'after', t+1, 'tries', flush=True)
    # local improvement
    Q = best[1]; cur = best[0]; step = 0.2
    for it in range(400):
        if cur == 0: break
        A = rng.normal(size=(4,4))*step; A = A - A.T
        Qn = Q @ (np.eye(4) + A + A@A/2); Qn, Rm = np.linalg.qr(Qn); Qn = Qn*np.sign(np.diag(Rm))
        b, _ = score(Qn, cs)
        if b <= cur: Q, cur = Qn, b
        if it % 100 == 99: step /= 2
    print('after local search: #bad cells =', cur, flush=True)
    np.save(sys.argv[1].replace('.npy','_Qbest.npy'), Q)
