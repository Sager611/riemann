#!/usr/bin/env python3
"""bodydiam38.py (agent ub38): numerical diameter of convex bodies K = {|x - c_i|^2 <= r2_i} cap {<a_j, x> <= b_j} in R^4.
Stratum sampling: points on every stratum with 1, 2 or 3 active constraints (sphere/hyperplane intersections), filtered to K,
then the farthest pairs are polished by SLSQP (scipy). Returns a LOWER estimate of diam K (exact up to optimiser accuracy).
API: diam(balls, halfs, rng, ns=40, polish=6) -> (d, x, y)."""
import itertools, numpy as np
from scipy.optimize import minimize

def _inside(X, balls, halfs, tol=1e-10):
    ok = np.ones(len(X), bool)
    for c, r2 in balls: ok &= ((X - c) ** 2).sum(1) <= r2 + tol
    for a, b in halfs: ok &= X @ a <= b + tol
    return ok

def _sample_stratum(cons, ns, rng):
    # cons: list of ('s', c, r2) / ('h', a, b); returns points on the intersection of the boundaries (generic position)
    S = [c for c in cons if c[0] == 's']; H = [c for c in cons if c[0] == 'h']
    # reduce: intersection of spheres = sphere in the affine subspace where pairwise differences are hyperplanes
    lin_a, lin_b = [], []
    for (_, a, b) in H: lin_a.append(a); lin_b.append(b)
    if S:
        c0, r0 = S[0][1], S[0][2]
        for (_, c, r2) in S[1:]:
            # |x-c0|^2 - r0 = |x-c|^2 - r2  ->  2<x, c - c0> = r0 - r2 + |c|^2 - |c0|^2
            lin_a.append(2 * (c - c0)); lin_b.append(r0 - r2 + c @ c - c0 @ c0)
    if lin_a:
        A = np.array(lin_a); bvec = np.array(lin_b)
        if np.linalg.matrix_rank(A) < len(A): return np.zeros((0, 4))
        x0 = np.linalg.lstsq(A, bvec, rcond=None)[0]  # min-norm point of the affine subspace
        N = np.linalg.svd(A)[2][len(A):]  # basis of the null space (rows)
    else:
        x0 = np.zeros(4); N = np.eye(4)
    if not S:
        # flat: sample a big box in the affine subspace (only for 0-dim subspaces this matters); use random points
        if len(N) == 0: return x0[None]
        T = rng.uniform(-1, 1, size=(ns, len(N))); return x0 + T @ N
    # sphere |x - c0|^2 = r0 within the affine subspace: centre = projection of c0
    c0, r0 = S[0][1], S[0][2]
    cc = x0 + (c0 - x0) @ N.T @ N if len(N) else x0
    rho2 = r0 - ((cc - c0) ** 2).sum()
    if rho2 < 0 or len(N) == 0: return np.zeros((0, 4)) if rho2 < 0 else cc[None]
    W = rng.normal(size=(ns, len(N))); W /= np.linalg.norm(W, axis=1, keepdims=True)
    return cc + np.sqrt(rho2) * W @ N

def diam(balls, halfs, rng, ns=40, polish=6, extra=None):
    cons = [('s', c, r2) for c, r2 in balls] + [('h', a, b) for a, b in halfs]
    pts = [] if extra is None else [extra]
    for k in (1, 2, 3):
        for sub in itertools.combinations(range(len(cons)), k):
            Y = _sample_stratum([cons[i] for i in sub], ns, rng)
            if len(Y): pts.append(Y)
    Y = np.vstack(pts); Y = Y[_inside(Y, balls, halfs)]
    if len(Y) < 2: return 0.0, None, None
    nY = (Y ** 2).sum(1); D2 = nY[:, None] + nY[None] - 2 * Y @ Y.T
    flat = np.argsort(D2, axis=None)[::-1]
    best = (np.sqrt(max(D2.max(), 0)), Y[np.unravel_index(flat[0], D2.shape)[0]], Y[np.unravel_index(flat[0], D2.shape)[1]])
    seen = 0; tried = set()
    for f in flat[:200]:
        i, j = np.unravel_index(f, D2.shape)
        key = (i, j) if i < j else (j, i)
        if key in tried: continue
        tried.add(key); seen += 1
        if seen > polish: break
        z0 = np.r_[Y[i], Y[j]]
        cs = []
        for c, r2 in balls:
            cs.append({'type': 'ineq', 'fun': (lambda z, c=c, r2=r2: r2 - ((z[:4] - c) ** 2).sum())})
            cs.append({'type': 'ineq', 'fun': (lambda z, c=c, r2=r2: r2 - ((z[4:] - c) ** 2).sum())})
        for a, b in halfs:
            cs.append({'type': 'ineq', 'fun': (lambda z, a=a, b=b: b - z[:4] @ a)})
            cs.append({'type': 'ineq', 'fun': (lambda z, a=a, b=b: b - z[4:] @ a)})
        res = minimize(lambda z: -((z[:4] - z[4:]) ** 2).sum(), z0, jac=lambda z: np.r_[-2 * (z[:4] - z[4:]), 2 * (z[:4] - z[4:])],
                       constraints=cs, method='SLSQP', options={'maxiter': 200, 'ftol': 1e-12})
        z = res.x
        if _inside(z[None, :4], balls, halfs, 1e-9)[0] and _inside(z[None, 4:], balls, halfs, 1e-9)[0]:
            d = np.sqrt(((z[:4] - z[4:]) ** 2).sum())
            if d > best[0]: best = (d, z[:4], z[4:])
    return best

