"""geom5.py — numerical toolkit for five-contact configurations (agent low5). NUMERICAL ONLY (lower bounds on diameters).
Body = Omega5 ∩ cell: balls |x - c|^2 <= r2 (centre 0 radius^2 r, contacts p_a radius 1) and halfspaces a.x <= b.
Support points by a batched log-barrier Newton method; diameters by alternating support points (width-maximising pairs)."""
import numpy as np

def simplex_dirs():
    """5 unit vectors in R^4 with pairwise inner product -1/4 (regular simplex)."""
    E = np.eye(5) - 1.0 / 5
    # orthonormal basis of the hyperplane sum = 0
    Qm, _ = np.linalg.qr(np.vstack([np.ones(5), np.eye(5)[:4]]).T)
    B = Qm[:, 1:5]                       # 5x4, columns orthonormal, orthogonal to ones
    U = E @ B                            # rows: projections of e_i
    U /= np.linalg.norm(U, axis=1, keepdims=True)
    return U

def rand_rot(rng):
    M = rng.normal(size=(4, 4)); Q, R = np.linalg.qr(M); Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0: Q[:, 0] = -Q[:, 0]
    return Q

def bary0(P):
    """weights lam with sum lam = 1, sum lam_a p_a = 0 (P: 5x4)."""
    M = np.vstack([P.T, np.ones(5)]); rhs = np.r_[np.zeros(4), 1.0]
    return np.linalg.solve(M, rhs)

def omega_balls(P, r):
    Cb = np.vstack([np.zeros(4), P]); r2 = np.r_[r, np.ones(5)]
    return Cb, r2

def support_batch(Cb, r2, A, b, U, X0, mu0=1e-1, mu_min=1e-12, shrink=0.1, newton=8):
    """Batched: maximise <U_k, x> over {|x - Cb_k,i|^2 <= r2_k,i ; A_k,j x <= b_k,j}. X0 strictly feasible.
    Cb (N,nb,4) r2 (N,nb) A (N,nh,4) b (N,nh) U (N,4) X0 (N,4). Returns X (N,4)."""
    X = X0.copy(); mu = mu0; N = X.shape[0]; I4 = np.eye(4)
    while mu >= mu_min:
        for _ in range(newton):
            D = X[:, None, :] - Cb
            sb = r2 - np.einsum('nbi,nbi->nb', D, D)
            sh = b - np.einsum('nhi,ni->nh', A, X)
            ib = 1.0 / sb; ih = 1.0 / sh
            g = U - mu * (2 * np.einsum('nb,nbi->ni', ib, D) + np.einsum('nh,nhi->ni', ih, A))
            H = -mu * (2 * ib.sum(1)[:, None, None] * I4 + 4 * np.einsum('nb,nbi,nbj->nij', ib * ib, D, D)
                       + np.einsum('nh,nhi,nhj->nij', ih * ih, A, A))
            dx = -np.linalg.solve(H, g[..., None])[..., 0]
            # max feasible step
            Ad = np.einsum('nhi,ni->nh', A, dx)
            th = np.where(Ad > 0, sh / np.where(Ad > 0, Ad, 1), np.inf).min(1)
            dd = np.einsum('ni,ni->n', dx, dx)[:, None]; Dd = np.einsum('nbi,ni->nb', D, dx)
            # |D + t dx|^2 = r2 - sb + 2 t Dd + t^2 dd < r2  <=>  dd t^2 + 2 Dd t - sb < 0 ; positive root
            disc = Dd * Dd + dd * sb
            tb = ((-Dd + np.sqrt(disc)) / np.where(dd > 0, dd, 1)).min(1)
            t = np.minimum(1.0, 0.9 * np.minimum(th, tb))
            X = X + t[:, None] * dx
        mu *= shrink
    return X

def interior_points(Cb, r2, A, b, R, rng, M=4096):
    """For each body k pick a sampled point maximising the min slack (ball slacks scaled). Returns X0 (N,4), ok (N,)."""
    N = Cb.shape[0]
    Z = rng.normal(size=(M, 4)); Z *= (R * rng.uniform(0, 1, M) ** 0.25 / np.linalg.norm(Z, axis=1))[:, None]
    X0 = np.zeros((N, 4)); ok = np.zeros(N, bool)
    for k in range(N):
        sb = r2[k][None, :] - ((Z[:, None, :] - Cb[k][None]) ** 2).sum(2)
        sh = b[k][None, :] - Z @ A[k].T
        s = np.minimum(sb.min(1), sh.min(1) if A.shape[1] else np.inf)
        j = np.argmax(s); X0[k] = Z[j]; ok[k] = s[j] > 0
    return X0, ok

def diam_batch(Cb, r2, A, b, X0, U0, iters=25):
    """Alternating support points from starting directions. Cb.. per row; U0 (N,4).
    Returns width |x+ - x-| (N,), Xp, Xm."""
    U = U0 / np.linalg.norm(U0, axis=1, keepdims=True)
    for it in range(iters):
        Xp = support_batch(Cb, r2, A, b, U, X0)
        Xm = support_batch(Cb, r2, A, b, -U, X0)
        V = Xp - Xm; w = np.linalg.norm(V, axis=1)
        U = V / np.maximum(w, 1e-15)[:, None]
    return w, Xp, Xm

def cell_diams(P, r, Hs, rng, nstart=24, iters=25):
    """P (5,4) contacts, r, Hs = list of (A_i (nh,4), b_i (nh,)) cells (same nh). Returns per-cell max width, witness pairs."""
    R = np.sqrt(r); Cb0, r20 = omega_balls(P, r); nc = len(Hs)
    Cb = np.repeat(Cb0[None], nc, 0); r2 = np.repeat(r20[None], nc, 0)
    A = np.stack([h[0] for h in Hs]); b = np.stack([h[1] for h in Hs])
    X0, ok = interior_points(Cb, r2, A, b, R, rng)
    idx = np.repeat(np.arange(nc), nstart)
    U0 = rng.normal(size=(nc * nstart, 4))
    w, Xp, Xm = diam_batch(Cb[idx], r2[idx], A[idx], b[idx], X0[idx], U0, iters)
    w = np.where(ok[idx], w, 0.0)
    out = []; pairs = []
    for c in range(nc):
        sel = np.where(idx == c)[0]; j = sel[np.argmax(w[sel])]
        out.append(w[j]); pairs.append((Xp[j], Xm[j]))
    return np.array(out), pairs

def contact_cells(P):
    Hs = []
    for i in range(5):
        A = np.array([P[j] - P[i] for j in range(5) if j != i]); Hs.append((A, np.zeros(4)))
    return Hs

def power_cells(P, w):
    Hs = []
    for i in range(5):
        A = np.array([P[j] - P[i] for j in range(5) if j != i]); bb = np.array([(w[i] - w[j]) / 2 for j in range(5) if j != i])
        Hs.append((A, bb))
    return Hs

def fan_cells(V, a=None):
    """V (5,4) fan directions (rows), apex a: cells {<x - a, V_j - V_i> <= 0}."""
    a = np.zeros(4) if a is None else a; Hs = []
    for i in range(5):
        A = np.array([V[j] - V[i] for j in range(5) if j != i]); Hs.append((A, A @ a))
    return Hs

def regular_config(r):
    return np.sqrt(r) * simplex_dirs()
