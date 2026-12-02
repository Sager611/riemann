#!/usr/bin/env python3
"""thmG_check.py — numerical sanity checks for Theorem G (Borsuk/agents/gadget/thmG.md).

(i)  inequality (1): |c_p - c_q|^2 >= 1/2(sum p^2 + sum q^2) - sum p_a q_b w_ab  on random placements of
     diameter <= 1 (all pairs of A x B treated as edges), and the Jung variant (1').
(ii) sharpness: the square of diagonal 1 (K4 in R^2), Radon partition = diagonals, vertex deficiency 1, c_p = c_q.
(iii) K_{d+2}: random d+2 points of diameter 1 in R^d, d = 2..8: Radon weights (LP), check that
     max(row sums, column sums) of W_AB >= 1 and min_{ab} |ab|^2 <= 2 r (r = squared circumradius, via an SOCP-free
     bound: r <= max_i |x_i - centroid|^2 is NOT a circumradius; we use the minimal enclosing ball from scipy minimize).
Usage: thmG_check.py [trials] [seed]
"""
import sys, math, json
import numpy as np
from scipy.optimize import linprog, minimize

T = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)

def normalise(X):
    D = np.sqrt(((X[:, None, :] - X[None, :, :]) ** 2).sum(-1))
    return X / D.max()

def check1(trials):
    worst = math.inf; worstJ = math.inf
    for _ in range(trials):
        d = int(rng.integers(1, 9)); na = int(rng.integers(1, 6)); nb = int(rng.integers(1, 6))
        X = normalise(rng.normal(size=(na + nb, d)) * rng.uniform(0.2, 1.0, size=(na + nb, 1)))
        A, B = X[:na], X[na:]
        p = rng.dirichlet(np.ones(na) * rng.uniform(0.2, 3)); q = rng.dirichlet(np.ones(nb) * rng.uniform(0.2, 3))
        W = 1 - ((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)
        lhs = ((p @ A - q @ B) ** 2).sum()
        rhs = 0.5 * ((p ** 2).sum() + (q ** 2).sum()) - p @ W @ q
        worst = min(worst, lhs - rhs)
        # Jung variant with r = max squared distance to the minimal-ball centre (computed)
        r = min_ball_r2(X)
        worstJ = min(worstJ, lhs - (1 - 2 * r - p @ W @ q))
    return worst, worstJ

def min_ball_r2(X):
    """squared radius of the minimal enclosing ball (convex QP via SLSQP on (c, t)); returns max_i |x_i - c|^2."""
    n, d = X.shape
    c0 = X.mean(0); t0 = ((X - c0) ** 2).sum(1).max()
    cons = [{'type': 'ineq', 'fun': lambda z: z[d] - ((X - z[:d]) ** 2).sum(1),
             'jac': lambda z: np.c_[2 * (X - z[:d]), np.ones(n)]}]
    res = minimize(lambda z: z[d], np.r_[c0, t0], jac=lambda z: np.r_[np.zeros(d), 1.0], constraints=cons,
                   method='SLSQP', options={'ftol': 1e-15, 'maxiter': 500})
    return ((X - res.x[:d]) ** 2).sum(1).max()

def radon(X):
    """Radon weights: the (generic, 1-dim) null vector z of [X^T; 1^T] (d+2 points in R^d)."""
    n, d = X.shape
    M = np.vstack([X.T, np.ones(n)])
    _, s, Vt = np.linalg.svd(M)
    z = Vt[-1]
    if np.abs(M @ z).max() > 1e-9:
        return None
    return z

def check3(trials):
    out = {}
    for d in range(2, 9):
        mn_def = math.inf; viol_len = 0; mn_gap = math.inf
        for _ in range(trials // 7 + 1):
            X = normalise(rng.normal(size=(d + 2, d)))
            z = radon(X)
            if z is None:
                continue
            A = np.where(z > 1e-12)[0]; B = np.where(z < -1e-12)[0]
            p = z[A] / z[A].sum(); q = -z[B] / (-z[B]).sum()
            W = 1 - ((X[A][:, None, :] - X[B][None, :, :]) ** 2).sum(-1)
            m = max(W.sum(1).max(), W.sum(0).max())
            mn_def = min(mn_def, m)
            r = min_ball_r2(X)
            D2 = ((X[:, None, :] - X[None, :, :]) ** 2).sum(-1)
            np.fill_diagonal(D2, 9)
            if D2.min() > 2 * r + 1e-9:
                viol_len += 1
            mn_gap = min(mn_gap, 2 * r - D2.min())
        out[d] = {'min over trials of max row/col deficiency (pred >= 1)': round(mn_def, 6),
                  'violations of min |ab|^2 <= 2r': viol_len, 'min (2r - min|ab|^2)': round(mn_gap, 6)}
    return out

def square():
    s = 1 / math.sqrt(2)
    X = np.array([[0, 0], [s, 0], [s, s], [0, s]]) * 1.0
    A, B = X[[0, 2]], X[[1, 3]]
    W = 1 - ((A[:, None, :] - B[None, :, :]) ** 2).sum(-1)
    return {'row sums': W.sum(1).tolist(), 'col sums': W.sum(0).tolist(), 'c_p - c_q': (A.mean(0) - B.mean(0)).tolist()}

if __name__ == '__main__':
    w1, wJ = check1(T)
    print(json.dumps({'(1) min lhs-rhs (pred >= 0)': w1, "(1') min lhs-rhs (pred >= -1e-9)": wJ}))
    print(json.dumps({'square': square()}))
    print(json.dumps({'K_{d+2} Radon': check3(T)}))
