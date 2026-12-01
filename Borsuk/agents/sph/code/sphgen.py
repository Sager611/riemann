"""Generators of finite spherical sets X on S^3 (unit sphere in R^4) with diametral angle theta (all <x,y> >= t = cos theta)
and many diametral pairs (<x,y> = t up to round-off).  Numerical test material only."""
import numpy as np

def nrm(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)

def circle_pts(a, b, t, rng, k=1):
    """random points y on S^3 with <y,a> = t = <y,b> (if they exist)"""
    # y = alpha a + beta b + w,  w ⟂ a,b ; solve alpha + beta g = t, alpha g + beta = t, g = <a,b>
    g = a @ b
    if abs(1 - g * g) < 1e-12:
        return None
    al = be = t / (1 + g)
    base = al * a + be * b
    r2 = 1 - base @ base
    if r2 <= 1e-12:
        return None
    Q, _ = np.linalg.qr(np.stack([a, b], 1), mode='complete')
    P = Q[:, 2:]            # basis of {a,b}^perp
    out = []
    for _ in range(k):
        u = nrm(rng.normal(size=2))
        out.append(base + np.sqrt(r2) * (P @ u))
    return out

def sphere_pt(a, t, rng):
    """random point y with <y,a> = t"""
    w = rng.normal(size=4); w -= (w @ a) * a; w = nrm(w)
    return t * a + np.sqrt(1 - t * t) * w

def triple_pts(a, b, c, t):
    """points y with <y,a>=<y,b>=<y,c>=t (0 or 2 of them)"""
    A = np.stack([a, b, c])
    # y = A^T z + s n, n unit normal to span(a,b,c)
    G = A @ A.T
    try:
        z = np.linalg.solve(G, np.full(3, t))
    except np.linalg.LinAlgError:
        return []
    base = A.T @ z
    r2 = 1 - base @ base
    if r2 < -1e-12:
        return []
    Q, _ = np.linalg.qr(A.T, mode='complete'); n = Q[:, 3]
    r = np.sqrt(max(r2, 0))
    return [base + r * n, base - r * n]

def greedy(theta_deg, N, seed, tries=4000, mix=(0.3, 0.4, 0.3)):
    rng = np.random.default_rng(seed); t = np.cos(np.radians(theta_deg))
    X = [nrm(rng.normal(size=4))]
    X.append(sphere_pt(X[0], t, rng))
    tol = 1e-11
    for _ in range(tries):
        if len(X) >= N: break
        Xa = np.array(X); r = rng.random(); cands = []
        if r < mix[0] or len(X) < 3:
            cands = [sphere_pt(X[rng.integers(len(X))], t, rng)]
        elif r < mix[0] + mix[1]:
            i, j = rng.choice(len(X), 2, replace=False)
            c = circle_pts(Xa[i], Xa[j], t, rng); cands = c or []
        else:
            i, j, k = rng.choice(len(X), 3, replace=False)
            cands = triple_pts(Xa[i], Xa[j], Xa[k], t)
        for y in cands:
            y = nrm(y)
            if np.all(Xa @ y >= t - tol) and np.all(Xa @ y <= 1 - 1e-6):
                X.append(y); break
    return np.array(X), t

def edges(X, t, tol=1e-9):
    G = X @ X.T
    I, J = np.nonzero(np.triu(G <= t + tol, 1))
    return list(zip(I.tolist(), J.tolist()))
