import numpy as np
from scipy.optimize import nnls
def ldp(A, b):
    E = np.vstack([A.T, b[None]]); f = np.zeros(5); f[4] = 1.0
    lam, _ = nnls(E, f, maxiter=50 * E.shape[1])
    rr = E @ lam - f
    if np.linalg.norm(rr) < 1e-13 or abs(rr[4]) < 1e-15: return np.inf
    u = -rr[:4] / rr[4]
    return float(u @ u)
def _filter(A, b, c, ct):
    # keep rows <a,u> >= b that can bind for some unit u in cap(c, theta) (cos theta = ct); row 0 (the cap itself) always kept
    na = np.linalg.norm(A, axis=1); na[na == 0] = 1e-300
    ang = np.arccos(np.clip((A @ c) / na, -1, 1)); th = np.arccos(np.clip(ct, -1, 1))
    mn = na * np.cos(np.minimum(np.pi, ang + th))
    keep = mn < b + 1e-12; keep[0] = True
    return A[keep], b[keep]
def rows_minus(X, y, r, filt=True):
    D = y[None] - X; d2 = np.einsum('ij,ij->i', D, D); keep = d2 > 1e-24
    A = np.vstack([y[None], D[keep]]); b = np.concatenate([[(y @ y + 1 - r) / 2], d2[keep] / 2])
    if filt:
        ny = np.linalg.norm(y); ct = b[0] / ny
        if ct > 1 + 1e-12: return A[:1], b[:1]
        A, b = _filter(A, b, y / ny, ct)
    return A, b
def rows_plus(X, y, r, s, filt=True):
    R = np.sqrt(r); D = y[None] - X; d2 = np.einsum('ij,ij->i', D, D); keep = d2 > 1e-24
    A = np.vstack([-y[None], -D[keep]]); b = np.concatenate([[(y @ y + 1 - (R + s) ** 2) / 2], (d2[keep] + 1 - (1 + s) ** 2) / 2])
    if filt:
        ny = np.linalg.norm(y); ct = b[0] / ny
        if ct > 1 + 1e-12: return A[:1], b[:1]
        A, b = _filter(A, b, -y / ny, ct)
    return A, b
