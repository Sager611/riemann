"""orthant.py - approximate orthant embeddings of spherical crux sets (open3b).
U(x) = (A(x), nu(x)) in R^5 (unit for spherical x; |x-y|^2 = 1 - <U,U'>).  Find O in O(5) maximising m = min_{x,j} (U O)_j.
If m >= 0: argmax colouring has classes with <U,U'> >= 1/5, i.e. diameter <= sqrt(4/5) = 0.8944.
Also report the argmax colouring's actual max class diameter.  Usage: orthant.py NSTART files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from scipy.optimize import minimize
from scipy.linalg import expm
rng = np.random.default_rng(0)
NST = int(sys.argv[1])
iu = np.triu_indices(5, 1)
def mat(p):
    A = np.zeros((5, 5)); A[iu] = p; A = A - A.T; return expm(A)
def Uof(X):
    return np.c_[c3b.Acoords(X), np.sqrt(2) * X[:, 2:4]]
for f in sys.argv[2:]:
    X = np.load(f) if f.endswith('.npy') else c3b.load_q3(f)
    X = X[:, :4]; d = c3b.delta(X); sph = np.abs(d) < 1e-6
    Xs = X[sph]; U = Uof(Xs)
    obj = lambda p: -np.min(U @ mat(p))
    best = (np.inf, None)
    for s in range(NST):
        p0 = rng.normal(size=10) * (0.3 if s % 2 else 1.5)
        r = minimize(obj, p0, method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-7, 'fatol': 1e-9})
        if r.fun < best[0]: best = (r.fun, r.x)
    O = mat(best[1]); C = np.argmax(U @ O, 1); D = np.sqrt(c3b.dist2(Xs)); w = 0
    for k in range(5):
        I = np.flatnonzero(C == k)
        if len(I) > 1: w = max(w, D[np.ix_(I, I)].max())
    print(f.split('/')[-1], 'n', len(X), 'spherical', int(sph.sum()), 'max-min coord', round(-best[0], 4), 'argmax class diam', round(w, 4), flush=True)

