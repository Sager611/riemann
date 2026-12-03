r"""xlib.py - shared loaders for the patch-extension tests (open3b, PATCH.md)."""
import itertools, json
import numpy as np
R = 1 / np.sqrt(3)
def load(f):
    if f.endswith('.json'):
        d = json.load(open(f))
        if 'SCALE' in d: return (np.array(d['points'], float) / d['SCALE'])[:, :4]
        from fractions import Fraction
        return np.array([[float(Fraction(v)) for v in p] for p in d['points']])[:, :4]
    if f.endswith('.txt'):
        import c3b; return np.asarray(c3b.load_q3(f), float)[:, :4]
    return np.load(f)[:, :4]
def contacts_row(X, tol=1e-6):
    """row version: the first three points, if they lie on the max-norm sphere and the centre is in their convex hull (else None)."""
    if len(X) < 3: return None
    rr = np.linalg.norm(X[:, :4], axis=1); R0 = rr.max()
    if np.any(np.abs(rr[:3] - R0) > 1e-4): return None
    A = np.vstack([X[:3, :4].T, np.ones(3)]); lam = np.linalg.lstsq(A, np.r_[np.zeros(4), 1.0], rcond=None)[0]
    if np.linalg.norm(A @ lam - np.r_[np.zeros(4), 1.0]) > 1e-6 or lam.min() < -1e-9: return None
    return [0, 1, 2]
def contacts(X, tol=1e-4):
    def ok(a, b, c):
        return all(abs(np.linalg.norm(X[i] - X[j]) - 1) < tol for i, j in ((a, b), (a, c), (b, c))) and np.linalg.norm(X[a] + X[b] + X[c]) < tol
    if len(X) >= 3 and ok(0, 1, 2): return [0, 1, 2]
    n = np.linalg.norm(X, axis=1); S = np.flatnonzero(np.abs(n - R) < tol)
    for a, b, c in itertools.combinations(S[:400], 3):
        if ok(a, b, c): return [int(a), int(b), int(c)]
    return None
def far_edges(X, T, chunk=2000):
    """pairs (i < j) with |x_i - x_j| >= T (1e-12 tolerance), chunked."""
    n = len(X); out = []; sq = np.sum(X * X, 1)
    for a in range(0, n, chunk):
        d2 = sq[a:a + chunk, None] + sq[None, :] - 2 * X[a:a + chunk] @ X.T
        I, J = np.nonzero(d2 >= T * T - 1e-12)
        m = J > I + a; out.append(np.stack([I[m] + a, J[m]], 1))
    return np.vstack(out) if out else np.zeros((0, 2), int)
def frame(X, ci):
    Pc = X[ci]; Wb = np.linalg.qr(Pc[:2].T)[0]; Pb = np.linalg.svd(np.eye(4) - Wb @ Wb.T)[0][:, :2]
    return Pc, Wb, Pb
