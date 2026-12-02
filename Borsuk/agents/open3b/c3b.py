"""c3b.py - core library for agent open3b (type-3 crux, r = 1/3).
Convention (crux/open3): contacts at angles 90, 210, 330 deg in W = (x1, x2), radius R = 1/sqrt3; Pi = (x3, x4).
Coordinates: A_k(x) = 1 - |x - p_k|^2 (>= 0 admissible), delta(x) = 1/3 - |x|^2 (>= 0), b(x) = (x3, x4), nu = sqrt2 b.
Identity: 1 - |x - y|^2 = <A, A'> + <nu, nu'> - 3 delta delta'  (Lorentz form, t = sqrt3 delta)."""
import itertools, math, numpy as np
from fractions import Fraction as F
R = math.sqrt(1 / 3)
ANG = np.radians([90.0, 210.0, 330.0])
P2 = np.c_[R * np.cos(ANG), R * np.sin(ANG)]
P = np.c_[P2, np.zeros((3, 2))]
def Acoords(X):
    return 1.0 - np.sum((X[:, None, :] - P[None]) ** 2, 2)
def delta(X): return 1.0 / 3 - np.sum(X * X, 1)
def bvec(X): return X[:, 2:4]
def admissible(X, tol=1e-9):
    D2 = dist2(X)
    return bool(np.all(delta(X) >= -tol) and np.all(Acoords(X) >= -tol) and np.all(D2 <= 1 + tol))
def dist2(X, Y=None):
    Y = X if Y is None else Y
    D = np.sum(X * X, 1)[:, None] + np.sum(Y * Y, 1)[None] - 2.0 * (X @ Y.T)
    return np.maximum(D, 0.0)
def edges(X, tol=1e-9):
    D2 = dist2(X); E = np.argwhere(np.triu(np.abs(D2 - 1) <= tol, 1)); return E
def far_edges(X, t):
    D2 = dist2(X); E = np.argwhere(np.triu(D2 >= t * t - 1e-12, 1)); return E
def load_q3(path):
    X = []
    for line in open(path):
        if line.startswith('#'): continue
        tok = line.split('#')[0].split()
        if len(tok) < 8: continue
        X.append([float(F(tok[2 * i])) + float(F(tok[2 * i + 1])) * math.sqrt(3) for i in range(4)])
    return np.array(X)
def sat_colour(n, E, K=5, fix=None, forbid=None, extra=None):
    """fix: dict i->colour; forbid: list of (i, c); extra: list of clauses over var(i,c)=i*K+c+1. Returns colour array or None."""
    from pysat.solvers import Cadical153
    s = Cadical153(); v = lambda i, c: int(i) * K + c + 1
    for i in range(n): s.add_clause([v(i, c) for c in range(K)])
    for i, j in E:
        for c in range(K): s.add_clause([-v(i, c), -v(j, c)])
    if fix:
        for i, c in fix.items(): s.add_clause([v(i, c)])
    if forbid:
        for i, c in forbid: s.add_clause([-v(i, c)])
    if extra:
        for cl in extra: s.add_clause(cl)
    ok = s.solve(); col = None
    if ok:
        m = set(l for l in s.get_model() if l > 0)
        col = np.array([next(c for c in range(K) if v(i, c) in m) for i in range(n)])
    s.delete(); return col
def check_col(E, col):
    return int(sum(1 for i, j in E if col[i] == col[j]))
def max_margin(X, lo=0.5, hi=1.0, it=14, K=5):
    """largest-margin colouring by bisection on t: returns (t*, colouring at t*) with t* = smallest t found colourable."""
    best = None; D2 = dist2(X)
    for _ in range(it):
        t = (lo + hi) / 2
        E = np.argwhere(np.triu(D2 >= t * t - 1e-12, 1))
        col = sat_colour(len(X), E, K, fix={0: 0, 1: 1, 2: 2})
        if col is None: lo = t
        else: hi = t; best = col
    return hi, best

