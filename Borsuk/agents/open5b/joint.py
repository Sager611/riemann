"""joint.py — joint search (configuration + KKM blocker) for the ALIGNED regular fan with per-K apex (agent open5b). NUMERICAL.

Frame fixed to U (unit regular simplex rows u_t). WLOG: contacts P (rows p_t, |p_t|^2 = r) with M = sum_t p_t u_t^T symmetric positive
definite have Procrustes-aligned frame exactly U (polar factor of M is I). Blocker (Theorem KKM): offsets b (b_0 = 0), points x_s, y_s
(rows X[s], X[s+5]) in cell s with gap gamma, |x_s - y_s| >= T, all ten points in the ball (r - eps_in), within 1 - slack of every contact,
cross pairs <= 1 - slack, pair distances <= 1. Modes: maxT (r fixed) or maxr (T fixed). SLSQP with analytic Jacobians.
"""
import numpy as np, json, sys, os, time
from scipy.optimize import minimize

def basisH():
    Qm, _ = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T)
    return Qm[:, 1:5]                     # 5x4 orthonormal, orthogonal to ones (same as open5 geom5)
BH = basisH()
U = BH / np.linalg.norm(BH, axis=1, keepdims=True)   # rows u_t = B[t]/|B[t]|, <u_s,u_t> = -1/4
NV = 66
iP = lambda t, k: 4 * t + k
ib = lambda s: 19 + s                      # s = 1..4 -> 20..23
iX = lambda i, k: 24 + 4 * i + k
IR, IT = 64, 65
PAIRS = [(i, j) for i in range(10) for j in range(i + 1, 10) if not (j == i + 5)]
CP = [(s, t) for s in range(5) for t in range(s + 1, 5)]

def unpack(z):
    P = z[:20].reshape(5, 4); b = np.r_[0.0, z[20:24]]; X = z[24:64].reshape(10, 4)
    return P, b, X, z[IR], z[IT]

def facet_dists(P):
    out = []
    for m in range(5):
        Q = np.delete(P, m, 0); A = Q[1:] - Q[0]; n = np.linalg.svd(A)[2][-1]; out.append(abs(n @ Q[0]))
    return np.array(out)

from itertools import combinations as _comb
def dist_conv(x, T):
    best = np.inf
    for k in range(1, len(T) + 1):
        for F in _comb(range(len(T)), k):
            A = T[list(F)]
            if k == 1: y = A[0]; mu = np.ones(1)
            else:
                E = (A[1:] - A[0]).T; c, *_ = np.linalg.lstsq(E, x - A[0], rcond=None); mu = np.r_[1 - c.sum(), c]; y = A[0] + E @ c
            if mu.min() >= -1e-12: best = min(best, np.linalg.norm(x - y))
    return best

def etas(P):
    lam, _ = bary(P)
    return np.array([lam[m] * dist_conv(P[m], np.delete(P, m, 0)) for m in range(5)])

def bary(P):
    G = np.vstack([P.T, np.ones(5)]); lam = np.linalg.solve(G, np.r_[np.zeros(4), 1.0]); return lam, G

class Prob:
    def __init__(s, mode, fixval, gamma=2e-4, slack=1e-7, eps_in=1e-6, lamfloor=1e-3, dmin=0.0, cslack=1e-7, etamin=0.0, rcap=1.0):
        s.mode, s.fixval, s.gamma, s.slack, s.eps_in, s.lamfloor, s.dmin, s.cslack = mode, fixval, gamma, slack, eps_in, lamfloor, dmin, cslack
        s.etamin, s.rcap = etamin, rcap
    def eq(s, z):
        P, b, X, r, T = unpack(z)
        M = P.T @ U
        out = list((P ** 2).sum(1) - r) + [M[j, k] - M[k, j] for j in range(4) for k in range(j + 1, 4)]
        out.append((T - s.fixval) if s.mode == 'maxr' else (r - s.fixval))
        return np.array(out)
    def eq_jac(s, z):
        P, b, X, r, T = unpack(z)
        J = np.zeros((12, NV))
        for t in range(5):
            J[t, iP(t, 0):iP(t, 0) + 4] = 2 * P[t]; J[t, IR] = -1
        row = 5
        for j in range(4):
            for k in range(j + 1, 4):
                for t in range(5):
                    J[row, iP(t, j)] += U[t, k]; J[row, iP(t, k)] -= U[t, j]
                row += 1
        J[11, IT if s.mode == 'maxr' else IR] = 1
        return J
    def ineq(s, z):
        P, b, X, r, T = unpack(z)
        o = []
        o += [1 - s.cslack - ((P[a] - P[c]) ** 2).sum() for a, c in CP]              # 10
        lam, _ = bary(P); o += list(lam - s.lamfloor)                              # 5
        o += list(facet_dists(P) - s.dmin)                                         # 5
        if s.etamin > 0: o += list(etas(P) - s.etamin)                             # 5 (optional)
        o.append(s.rcap - r)                                                       # 1
        o += list(r - s.eps_in - (X ** 2).sum(1))                                  # 10
        o += list((1 - s.slack - ((X[:, None, :] - P[None]) ** 2).sum(2)).ravel()) # 50
        for i in range(10):
            si = i % 5
            for t in range(5):
                if t != si: o.append(X[i] @ (U[si] - U[t]) + b[si] - b[t] - s.gamma)   # 40
        o += [1 - s.slack - ((X[i] - X[j]) ** 2).sum() for i, j in PAIRS]          # 40
        o += [((X[k] - X[k + 5]) ** 2).sum() - T * T for k in range(5)]            # 5
        o += [1 - ((X[k] - X[k + 5]) ** 2).sum() for k in range(5)]                # 5
        return np.array(o)
    def ineq_jac(s, z):
        P, b, X, r, T = unpack(z)
        rows = []
        def R(): v = np.zeros(NV); rows.append(v); return v
        for a, c in CP:
            v = R(); d = P[a] - P[c]; v[iP(a, 0):iP(a, 0) + 4] = -2 * d; v[iP(c, 0):iP(c, 0) + 4] = 2 * d
        lam, G = bary(P); Gi = np.linalg.inv(G)
        for sidx in range(5):
            v = R()
            for t in range(5):
                for k in range(4): v[iP(t, k)] = -Gi[sidx, k] * lam[t]
        h = 1e-7; Jd = np.zeros((5, 20)); p0 = P.ravel()
        for k in range(20):
            e = np.zeros(20); e[k] = h
            Jd[:, k] = (facet_dists((p0 + e).reshape(5, 4)) - facet_dists((p0 - e).reshape(5, 4))) / (2 * h)
        for m in range(5):
            v = R(); v[:20] = Jd[m]
        if s.etamin > 0:
            Je = np.zeros((5, 20))
            for k in range(20):
                e = np.zeros(20); e[k] = h
                Je[:, k] = (etas((p0 + e).reshape(5, 4)) - etas((p0 - e).reshape(5, 4))) / (2 * h)
            for m in range(5):
                v = R(); v[:20] = Je[m]
        v = R(); v[IR] = -1
        for i in range(10):
            v = R(); v[iX(i, 0):iX(i, 0) + 4] = -2 * X[i]; v[IR] = 1
        for i in range(10):
            for t in range(5):
                v = R(); d = X[i] - P[t]; v[iX(i, 0):iX(i, 0) + 4] = -2 * d; v[iP(t, 0):iP(t, 0) + 4] = 2 * d
        for i in range(10):
            si = i % 5
            for t in range(5):
                if t == si: continue
                v = R(); v[iX(i, 0):iX(i, 0) + 4] = U[si] - U[t]
                if si >= 1: v[ib(si)] += 1
                if t >= 1: v[ib(t)] -= 1
        for i, j in PAIRS:
            v = R(); d = X[i] - X[j]; v[iX(i, 0):iX(i, 0) + 4] = -2 * d; v[iX(j, 0):iX(j, 0) + 4] = 2 * d
        for k in range(5):
            v = R(); d = X[k] - X[k + 5]; v[iX(k, 0):iX(k, 0) + 4] = 2 * d; v[iX(k + 5, 0):iX(k + 5, 0) + 4] = -2 * d; v[IT] = -2 * T
        for k in range(5):
            v = R(); d = X[k] - X[k + 5]; v[iX(k, 0):iX(k, 0) + 4] = -2 * d; v[iX(k + 5, 0):iX(k + 5, 0) + 4] = 2 * d
        return np.array(rows)
    def solve(s, z0, maxiter=500):
        obj = IT if s.mode == 'maxT' else IR
        f = lambda z: -z[obj]
        def g(z): v = np.zeros(NV); v[obj] = -1; return v
        res = minimize(f, z0, jac=g, method='SLSQP', constraints=[{'type': 'eq', 'fun': s.eq, 'jac': s.eq_jac},
                       {'type': 'ineq', 'fun': s.ineq, 'jac': s.ineq_jac}], options={'maxiter': maxiter, 'ftol': 1e-12})
        z = res.x
        return z, s.check(z)
    def check(s, z):
        P, b, X, r, T = unpack(z)
        e = np.abs(s.eq(z)).max(); i = s.ineq(z).min()
        M = P.T @ U; ev = np.linalg.eigvalsh((M + M.T) / 2).min()
        lam, _ = bary(P)
        return {'eqviol': float(e), 'ineqmin': float(i), 'Mmin_eig': float(ev), 'lam_min': float(lam.min()), 'd': float(facet_dists(P).min()), 'eta_min': float(etas(P).min()), 'r': float(r), 'T': float(T)}

def align(P):
    """rotate contacts so that the Procrustes frame is U: returns P W, W (apply X W too)."""
    M = P.T @ U
    A, S, Bt = np.linalg.svd(M.T)                # polar factor of M^T = W
    W = A @ Bt
    return P @ W, W

def start_from(P, X, b, r, T):
    z = np.zeros(NV); z[:20] = P.ravel(); z[20:24] = b[1:] - b[0]; z[24:64] = X.ravel(); z[IR] = r; z[IT] = T; return z

def random_conf(rng, r, jitter=0.25):
    A = np.eye(4) + jitter * rng.normal(size=(4, 4)); A = (A + A.T) / 2
    w, V = np.linalg.eigh(A); w = np.clip(w, 0.3, None); A = V @ np.diag(w) @ V.T
    Q = A @ U.T                                # columns A u_t
    pts = Q.T                                  # rows A u_t
    # circumcentre c: |pts_t - c|^2 equal
    D = 2 * (pts[1:] - pts[0]); rhs = (pts[1:] ** 2).sum(1) - (pts[0] ** 2).sum()
    c = np.linalg.solve(D, rhs); P = pts - c
    P *= np.sqrt(r) / np.linalg.norm(P[0])
    return P

def random_X(rng, P, r, b0):
    R = np.sqrt(r)
    Z = rng.normal(size=(20000, 4)); Z *= (R * rng.uniform(0.7, 1, 20000) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
    ok = (((Z[:, None, :] - P[None]) ** 2).sum(2) <= 1).all(1); Z = Z[ok]
    cl = np.argmax(Z @ U.T + b0, 1); X0 = np.zeros((10, 4))
    for s in range(5):
        W = Z[cl == s]
        if len(W) < 2: return None
        i = rng.integers(len(W)); d = ((W - W[i]) ** 2).sum(1); j = int(np.argmax(np.where(d <= 1, d, -1)))
        X0[s], X0[s + 5] = W[i], W[j]
    return X0

def dump(z, info, path):
    P, b, X, r, T = unpack(z)
    json.dump({'P': P.tolist(), 'b': b.tolist(), 'X': X.tolist(), 'r': float(r), 'T': float(T), 'U': U.tolist(), 'info': info}, open(path, 'w'))

