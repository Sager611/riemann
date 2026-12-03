"""t4dlib.py (agent t4dep): NUMERICAL helpers — configurations, outer body, cell diameters via libt4d (double normals)."""
import ctypes, os, numpy as np
_here = os.path.dirname(os.path.abspath(__file__))
_lib = ctypes.CDLL(os.environ.get('T4D_LIB') or os.path.join(_here, '..', '..', '.scratch', 'libt4d.dylib'))
_dp = ctypes.POINTER(ctypes.c_double)
_lib.t4d_interior.restype = ctypes.c_double
_lib.t4d_interior.argtypes = [ctypes.c_int, _dp, _dp, ctypes.c_int, _dp, _dp, _dp]
_lib.t4d_diam.restype = ctypes.c_double
_lib.t4d_diam.argtypes = [ctypes.c_int, _dp, _dp, ctypes.c_int, _dp, _dp, _dp, ctypes.c_int, _dp, ctypes.c_int, _dp]
_lib.t4d_maxdist.restype = ctypes.c_double
_lib.t4d_maxdist.argtypes = [ctypes.c_int, _dp, _dp, ctypes.c_int, _dp, _dp, _dp, ctypes.c_int, _dp, _dp, ctypes.c_int, _dp, _dp, _dp,
                             ctypes.c_int, _dp, ctypes.c_int, _dp]
def _p(a): return a.ctypes.data_as(_dp)
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
def tet(q):
    """q = squared edges (q01,q02,q03,q12,q13,q23) -> (X 4x3 centred at circumcentre, r, barycentric weights of 0).
    Canonical, machine-independent embedding (as t4pd.c): E = Gram(e_j = q_{j+1} - q_1) = L L^T (Cholesky), e_j = row j of L,
    q_1 solves L q_1 = -eps/2, q_{j+1} = q_1 + e_j."""
    Q = np.zeros((4, 4))
    for (a, b), v in zip(PAIRS, q): Q[a, b] = Q[b, a] = v
    E = np.array([[Q[0, j + 1] if j == k else 0.5 * (Q[0, j + 1] + Q[0, k + 1] - Q[j + 1, k + 1]) for k in range(3)] for j in range(3)])
    L = np.linalg.cholesky(E); eps = np.diag(E)
    q1 = np.zeros(3)
    for j in range(3): q1[j] = (-0.5 * eps[j] - L[j, :j] @ q1[:j]) / L[j, j]
    X = np.vstack([q1, q1 + L[0], q1 + L[1], q1 + L[2]])
    r = float(np.mean(np.sum(X ** 2, 1))); lam = np.linalg.solve(np.vstack([X.T, np.ones(4)]), np.r_[0, 0, 0, 1.0])
    return X, r, lam
class Body:
    def __init__(self, centers, r2, A, b):
        self.c = np.ascontiguousarray(centers, float).reshape(-1, 4); self.r2 = np.ascontiguousarray(r2, float)
        self.A = np.ascontiguousarray(A, float).reshape(-1, 4); self.b = np.ascontiguousarray(b, float)
        self.nb, self.nh = len(self.r2), len(self.b)
    def interior(self, x0=None):
        x = np.zeros(4) if x0 is None else np.array(x0, float)
        s = _lib.t4d_interior(self.nb, _p(self.c), _p(self.r2), self.nh, _p(self.A), _p(self.b), _p(x)); return s, x
    def diam(self, U0, maxit=200, x0=None):
        s, x = self.interior(x0)
        if not (s > 1e-12): return 0.0, None, s
        U0 = np.ascontiguousarray(U0, float).reshape(-1, 4); m = self.nb + self.nh; out = np.zeros(len(U0) * (13 + 2 * m))
        best = _lib.t4d_diam(self.nb, _p(self.c), _p(self.r2), self.nh, _p(self.A), _p(self.b), _p(x), len(U0), _p(U0), maxit, _p(out))
        return best, out.reshape(len(U0), 13 + 2 * m), s
def maxdist(BA, BB, U0, maxit=200, xA=None, xB=None):
    """max |x - y|, x in BA, y in BB (double normals). Returns (best, rows) with rows [w, u, x, y, lamA, lamB]."""
    sA, xa = BA.interior(xA); sB, xb = BB.interior(xB)
    if not (sA > 1e-12 and sB > 1e-12): return 0.0, None
    U0 = np.ascontiguousarray(U0, float).reshape(-1, 4); mA, mB = BA.nb + BA.nh, BB.nb + BB.nh
    out = np.zeros(len(U0) * (13 + mA + mB))
    best = _lib.t4d_maxdist(BA.nb, _p(BA.c), _p(BA.r2), BA.nh, _p(BA.A), _p(BA.b), _p(xa),
                            BB.nb, _p(BB.c), _p(BB.r2), BB.nh, _p(BB.A), _p(BB.b), _p(xb), len(U0), _p(U0), maxit, _p(out))
    return best, out.reshape(len(U0), 13 + mA + mB)
def starts(n, seed=0):
    rng = np.random.default_rng(seed); U = rng.normal(size=(n, 4)); U /= np.linalg.norm(U, axis=1, keepdims=True)
    return np.vstack([np.eye(4), U])
def omega_parts(X, r, ZT=0.5):
    """Outer body: B(0, sqrt r), B(q_i, 1), z <= ZT. X: 4x3 contacts."""
    P = np.c_[X, np.zeros(4)]; centers = np.vstack([np.zeros(4), P]); r2 = np.r_[r, np.ones(4)]
    return centers, r2, np.array([[0, 0, 0, 1.0]]), np.array([ZT])
