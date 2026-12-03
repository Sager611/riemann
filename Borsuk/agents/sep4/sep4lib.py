"""sep4lib.py (agent sep4): Open4 exact sets + rule SEP4 (separator = the four contacts, clustered by proximity; boundary lists;
list-colouring extension of the near-diameter graph G_T).  Labels: numerical (float distances; SAT is exact on the float graph).

SEP4c(delta, T): contacts closer than delta (transitively) form a cluster; cluster k gets anchored colour k; colours >= #clusters are FREE;
non-contact x: L(x) = FREE + [k : no contact of cluster k is at distance >= T from x]; colour G_T(X) - contacts from the lists.
delta = 0 gives SEP4-1 (singleton clusters): a 5-colouring of G_T(X) with the four contacts in four distinct colours."""
import json, glob, os
from fractions import Fraction as Fr
import numpy as np
from pysat.solvers import Cadical153

AG = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')


def _fr(t):
    return Fr(t)


def load_open4(include_big=True):
    """exact Open4-regime sets of crux3 (cert/um_*, cert/k6_exact, ub_exact/*, ub_exact/hybrid_rest/*) -> list of dicts"""
    files = sorted(glob.glob(os.path.join(AG, 'crux3/cert/um_*.json'))) + [os.path.join(AG, 'crux3/cert/k6_exact.json')]
    files += sorted(glob.glob(os.path.join(AG, 'crux3/ub_exact/*.json'))) + sorted(glob.glob(os.path.join(AG, 'crux3/ub_exact/hybrid_rest/*.json')))
    out = []
    for f in files:
        D = json.load(open(f), parse_float=Fr, parse_int=Fr)
        C = [[_fr(t) for t in p] for p in D['contacts']]
        P = [[_fr(t) for t in p] for p in D['points']]
        Cs = set(tuple(p) for p in C)
        Y = [p for p in P if tuple(p) not in Cs]
        R2s = [sum(t * t for t in p) for p in C]
        assert len(set(R2s)) == 1, f
        R2 = R2s[0]
        if not include_big and len(Y) > 1500:
            continue
        Xf = np.array([[float(t) for t in p] for p in C + Y], float)
        out.append(dict(name=os.path.relpath(f, os.path.join(AG, 'crux3'))[:-5], C=C, Y=Y, R2=R2, rf=float(R2), Xf=Xf))
    return out


def weights(P):
    """barycentric weights of 0 w.r.t. the 4 contacts (rows of P, float), least squares"""
    A = np.vstack([P.T, np.ones(len(P))])
    b = np.zeros(A.shape[0]); b[-1] = 1
    lam, *_ = np.linalg.lstsq(A, b, rcond=None)
    return lam


def far_pairs(X, tmin, block=512):
    """sparse list of pairs (i < j) with |x_i - x_j| >= tmin: arrays I, J, d"""
    n = len(X); n2 = (X * X).sum(1); I, J, Dd = [], [], []
    for s in range(0, n, block):
        G = X[s:s + block] @ X.T
        D2 = n2[s:s + block, None] + n2[None] - 2 * G
        ii, jj = np.nonzero(D2 >= tmin * tmin - 1e-12)
        ii = ii + s; m = jj > ii
        I.append(ii[m]); J.append(jj[m]); Dd.append(np.sqrt(np.maximum(D2[ii[m] - s, jj[m]], 0)))
    return np.concatenate(I), np.concatenate(J), np.concatenate(Dd)


def clusters(P, delta):
    """union-find on contacts with |p_a - p_b| < delta"""
    m = len(P); par = list(range(m))
    def f(a):
        while par[a] != a:
            a = par[a]
        return a
    for a in range(m):
        for b in range(a):
            if np.linalg.norm(P[a] - P[b]) < delta:
                par[f(a)] = f(b)
    roots = sorted(set(f(a) for a in range(m)))
    return [roots.index(f(a)) for a in range(m)], len(roots)


def sep4_lists(X, m, T, delta, ncol=5):
    """lists for the non-contacts (indices m..n-1) and the anchored colour of each contact"""
    P = X[:m]; cl, k = clusters(P, delta)
    free = list(range(k, ncol))
    Dc = np.sqrt(((X[:, None, :] - P[None]) ** 2).sum(2))
    farc = Dc >= T - 1e-12
    L = []
    for x in range(len(X)):
        if x < m:
            L.append([cl[x]]); continue
        L.append(free + [c for c in range(k) if not any(farc[x, a] for a in range(m) if cl[a] == c)])
    return L, cl, k


def list_colour(nodes, edges, L, ncol=5):
    """SAT list colouring; returns dict or None"""
    idx = {v: i for i, v in enumerate(nodes)}
    s = Cadical153(); var = lambda v, c: ncol * idx[v] + c + 1
    for v in nodes:
        if not L[v]:
            s.delete(); return None
        s.add_clause([var(v, c) for c in L[v]])
        for c in range(ncol):
            if c not in L[v]:
                s.add_clause([-var(v, c)])
    Ls = {v: set(L[v]) for v in nodes}
    for a, b in edges:
        a = int(a); b = int(b)
        for c in Ls[a] & Ls[b]:
            s.add_clause([-var(a, c), -var(b, c)])
    ok = s.solve()
    if not ok:
        s.delete(); return None
    mm = set(x for x in s.get_model() if x > 0); s.delete()
    return {v: next(c for c in range(ncol) if var(v, c) in mm) for v in nodes}


def sep4_test(X, m, T, delta, pairs=None):
    """True/False: SEP4c(delta, T) colours X (contacts = first m rows).  pairs = (I, J, d) with d >= some tmin <= T"""
    if pairs is None:
        pairs = far_pairs(X, T)
    I, J, d = pairs; sel = d >= T - 1e-12
    I, J = I[sel], J[sel]
    L, cl, k = sep4_lists(X, m, T, delta)
    # contact-contact far pairs inside one cluster kill the rule outright
    cc = (I < m) & (J < m)
    for a, b in zip(I[cc], J[cc]):
        if cl[a] == cl[b]:
            return False, 'contacts of one cluster far apart'
    keep = (I >= m) & (J >= m)
    E = zip(I[keep], J[keep])
    nodes = list(range(m, len(X)))
    if any(not L[v] for v in nodes):
        return False, 'empty list'
    col = list_colour(nodes, E, L)
    return (col is not None), (col if col is not None else 'UNSAT')


def col_test(X, T, pairs=None, ncol=5):
    """plain 5-colourability of G_T(X)"""
    if pairs is None:
        pairs = far_pairs(X, T)
    I, J, d = pairs; sel = d >= T - 1e-12
    I, J = I[sel], J[sel]
    n = len(X); L = [list(range(ncol)) for _ in range(n)]
    # symmetry breaking: colour one endpoint of the first edge 0, the other 1
    if len(I):
        L[int(I[0])] = [0]; L[int(J[0])] = [1]
    return list_colour(list(range(n)), zip(I, J), L, ncol) is not None


def value(test, lo=0.80, hi=1.0, tol=1e-4):
    """smallest t in [lo, hi] (to tol) with test(t) True, assuming monotone; returns hi + 1 if test(hi) fails"""
    if not test(hi):
        return hi + 1
    if test(lo):
        return lo
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if test(mid):
            hi = mid
        else:
            lo = mid
    return hi
