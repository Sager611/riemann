
# fanwit: numerical sanity checks for Theorem NW (sphere: no finite witness for rotation-dependent fans)
import numpy as np, sys, itertools, math
rng = np.random.default_rng(1)

def simplex4():
    # regular simplex u_0..u_4 in R^4, |u|=1, <u_s,u_t>=-1/4
    E = np.eye(5) - 0.2*np.ones((5,5))
    # orthonormal basis of 1^perp
    B = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T)[0][:,1:5]
    U = (E @ B) * math.sqrt(5)/2
    return U
U = simplex4()
G = U @ U.T
assert np.allclose(np.diag(G),1) and np.allclose(G[~np.eye(5,dtype=bool)],-0.25)

def haar_O4(n):
    A = rng.standard_normal((n,4,4))
    Q, R = np.linalg.qr(A)
    d = np.sign(np.einsum('nii->ni', R))
    return Q * d[:,None,:]

def cells(X, Q, b):
    # X: (m,4), frame v_t = Q u_t, offsets b (5,) ; returns boolean (m,5) membership (closed, with tol)
    V = U @ Q.T          # rows v_t = Q u_t
    S = X @ V.T + b[None,:]
    mx = S.max(axis=1, keepdims=True)
    return S >= mx - 1e-12

def maxcell(X, Q, b):
    M = cells(X, Q, b)
    best = 0.0
    for s in range(5):
        P = X[M[:,s]]
        if len(P) >= 2:
            D = np.sqrt(((P[:,None,:]-P[None,:,:])**2).sum(-1))
            best = max(best, D.max())
    return best

R = 0.5
TR = R*math.sqrt(10/3)
print("T_R =", TR, " sqrt(5/6) =", math.sqrt(5/6))

# (1) Lemma Chord: max chord of C_0 cap S_R is T_R, attained at opposite-edge midpoints
W = -U  # w_a = -u_a
mids = {}
for a,b in itertools.combinations(range(5),2):
    w = -(U[a]+U[b]); mids[(a,b)] = R*w/np.linalg.norm(w)
# check membership of opposite-edge midpoints in cell 0 and their distance
x = mids[(1,2)]; y = mids[(3,4)]
print("midpoint pair distance:", np.linalg.norm(x-y), " in cell0:", cells(np.vstack([x,y]), np.eye(4), np.zeros(5))[:,0])
# random search for long chords in cell 0
A = W[1:5].T   # columns w_1..w_4
best=0
for it in range(200000//1000):
    s = rng.random((1000,4))**3; t = rng.random((1000,4))**3
    xs = (s@A.T); ys=(t@A.T)
    xs = R*xs/np.linalg.norm(xs,axis=1,keepdims=True); ys = R*ys/np.linalg.norm(ys,axis=1,keepdims=True)
    d = np.linalg.norm(xs-ys,axis=1); best=max(best,d.max())
print("random max chord in cell0 cap S_R:", best, "<= T_R:", best <= TR+1e-12)

# (2) finite subsets of S_R: min over random rotations (central apex) of max cell diameter
for N in [30, 100, 300]:
    P = rng.standard_normal((N,4)); P = R*P/np.linalg.norm(P,axis=1,keepdims=True)
    Qs = haar_O4(3000)
    vals = [maxcell(P, Q, np.zeros(5)) for Q in Qs]
    print("N=%d: min over 3000 rotations (central apex) of max cell diam = %.6f  (T_R - that = %.2e)" % (N, min(vals), TR-min(vals)))

# (3) grid net K_n of S_R: random fans (Q, b) always have a cell of diameter >= T_R - C/n
def gridnet(n):
    pts=[]
    rngs = range(-n,n+1)
    for z in itertools.product(rngs, repeat=4):
        if max(abs(c) for c in z)==n: pts.append(z)
    P = np.array(pts,float); return R*P/np.linalg.norm(P,axis=1,keepdims=True)
for n in [3,4]:
    K = gridnet(n)
    Qs = haar_O4(200); worst=10
    for Q in Qs:
        b = rng.normal(0,0.15,5)
        worst = min(worst, maxcell(K,Q,b))
    print("grid net n=%d (%d pts): min over 200 random fans of max cell diam = %.5f ; T_R - that = %.4f ; n*(T_R-that)=%.3f" % (n, len(K), worst, TR-worst, n*(TR-worst)))

