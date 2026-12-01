"""P7 cell geometry in a-coordinates (p7cert).
Contacts p_1..p_5 on |p|^2 = r, 0 = sum lam_i p_i.  Cell of p_1: a_j = <x, p_1 - p_j> >= 0 (j = 2..5).
x = -sum_j a_j v_j with <v_j, p_k - p_1> = delta_jk, M = Gram(v) = E^{-1}, E = Gram(p_j - p_1).
|x - p_j|^2 = |x - p_1|^2 + 2 a_j ;  |x - p_1|^2 = a'Ma - 2<lam, a> + r ;  |x|^2 = a'Ma.
K' = {a >= 0 : a'Ma - 2<lam,a> + 2 max_j a_j <= 1 - r}   (unit balls); optional big ball a'Ma <= r.
|x - y|^2 = (a - b)' M (a - b)."""
import numpy as np, itertools
from scipy.optimize import minimize

def pos_from_edges2(D2):
    """D2: 5x5 squared distances.  Returns P (5x4) centred at the circumcentre, lam (5), r."""
    E = np.array([[(D2[0, j] + D2[0, k] - D2[j, k]) / 2 for k in range(1, 5)] for j in range(1, 5)])
    L = np.linalg.cholesky(E)          # rows = e_j coordinates
    eps = np.diag(E)
    cp = np.linalg.solve(L, eps / 2)   # circumcentre relative to p_1: <c, e_j> = eps_j / 2  -> L c = eps/2
    Q = np.vstack([np.zeros(4), L]) - cp
    lam_rest = np.linalg.solve(E, eps / 2)          # E lam = eps/2
    lam = np.r_[1 - lam_rest.sum(), lam_rest]
    return Q, lam, float(cp @ cp)

def cell_data(P, i=0):
    """M, lam (4, for the other contacts in order), r, order for the cell of contact i."""
    others = [j for j in range(5) if j != i]
    e = P[others] - P[i]
    E = e @ e.T
    M = np.linalg.inv(E)
    eps = np.diag(E)
    lam = np.linalg.solve(E, eps / 2)
    r = float(P[i] @ P[i])
    return M, lam, r, others

def tau(M, lam, r, al):
    Q = al @ M @ al; c = 1 - lam @ al
    return (1 - r) / (c + np.sqrt(c * c + (1 - r) * Q))

def vertices(M, lam, r, bigball=False):
    V = {}
    for S in itertools.product((0, 1), repeat=4):
        al = np.array(S, float); t = tau(M, lam, r, al); a = t * al
        if bigball and a @ M @ a > r:   # vertex violates the big ball: skip (not a vertex of the true body)
            continue
        V[S] = a
    return V

def vertex_diam2(M, lam, r, bigball=False):
    V = vertices(M, lam, r, bigball); best = (-1, None)
    for S, a in V.items():
        for T, b in V.items():
            d = a - b; v = d @ M @ d
            if v > best[0]: best = (v, (S, T))
    return best

def full_diam2(M, lam, r, bigball=False, nstart=40, seed=0):
    """local optimisation over (a, b) in K' x K' from vertex pairs and random starts"""
    rng = np.random.default_rng(seed)
    def cons_for(k):
        cs = [{'type': 'ineq', 'fun': (lambda z, k=k: z[4*k:4*k+4])}]
        cs.append({'type': 'ineq', 'fun': (lambda z, k=k: (1 - r) - (z[4*k:4*k+4] @ M @ z[4*k:4*k+4] - 2 * lam @ z[4*k:4*k+4]) - 2 * z[4*k:4*k+4])})
        if bigball: cs.append({'type': 'ineq', 'fun': (lambda z, k=k: r - z[4*k:4*k+4] @ M @ z[4*k:4*k+4])})
        return cs
    cons = cons_for(0) + cons_for(1)
    f = lambda z: -((z[:4] - z[4:]) @ M @ (z[:4] - z[4:]))
    V = vertices(M, lam, r, bigball); keys = list(V)
    starts = []
    pairs = sorted(((((V[S] - V[T]) @ M @ (V[S] - V[T])), S, T) for S in keys for T in keys), reverse=True)[:10]
    for _, S, T in pairs: starts.append(np.r_[V[S], V[T]])
    for _ in range(nstart):
        al, be = rng.uniform(0, 1, 4), rng.uniform(0, 1, 4)
        starts.append(np.r_[tau(M, lam, r, al) * al, tau(M, lam, r, be) * be])
    best = (-1, None)
    for z0 in starts:
        res = minimize(f, z0, constraints=cons, method='SLSQP', options={'maxiter': 500, 'ftol': 1e-14})
        z = res.x
        ok = all(np.min(c['fun'](z)) >= -1e-9 for c in cons)
        if ok and -res.fun > best[0]: best = (-res.fun, z.copy())
    return best

def family_edges(s):
    """9 unit edges, edge (1,4) (0-based, i.e. p_2 p_5) = s."""
    D2 = np.ones((5, 5)) - np.eye(5); D2[1, 4] = D2[4, 1] = s * s
    return D2
