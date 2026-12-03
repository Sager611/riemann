"""fd.py — ctypes wrapper for bin/libfastdiam.so (agent low5). NUMERICAL ONLY."""
import ctypes, os, numpy as np
_lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bin', 'libfastdiam.so'))
_dp = ctypes.POINTER(ctypes.c_double)
_lib.diam_bodies.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, _dp, _dp, _dp, _dp, _dp, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_ulonglong, _dp]
def _p(a): return np.ascontiguousarray(a, dtype=np.float64).ctypes.data_as(_dp)
def diam_bodies(C, R2, A, B, c0, rad, nstart=8, iters=20, seed=1):
    """C (n,nb,4) R2 (n,nb) A (n,nh,4) B (n,nh) c0 (n,4). Returns width (n,), xp (n,4), xm (n,4)."""
    C = np.ascontiguousarray(C, float); R2 = np.ascontiguousarray(R2, float); A = np.ascontiguousarray(A, float); B = np.ascontiguousarray(B, float)
    c0 = np.ascontiguousarray(c0, float)
    n, nb = R2.shape; nh = B.shape[1]; out = np.zeros((n, 9))
    _lib.diam_bodies(n, nb, nh, _p(C), _p(R2), _p(A), _p(B), _p(c0), float(rad), int(nstart), int(iters), int(seed), out.ctypes.data_as(_dp))
    return out[:, 0], out[:, 1:5], out[:, 5:9]
def cells_diam(P, r, Hs, nstart=8, iters=20, seed=1, extra_balls=None):
    """Omega5 = B(0,sqrt r) ∩ ⋂ B(p_a,1) [∩ extra balls (c, r2)] cut by each cell (A_i, b_i). Returns widths, pairs."""
    Cb = [np.zeros(4)] + list(P); r2 = [r] + [1.0] * len(P)
    if extra_balls is not None:
        for c, q in extra_balls: Cb.append(c); r2.append(q)
    Cb = np.array(Cb); r2 = np.array(r2); nc = len(Hs)
    A = np.stack([h[0] for h in Hs]); B = np.stack([h[1] for h in Hs])
    w, xp, xm = diam_bodies(np.repeat(Cb[None], nc, 0), np.repeat(r2[None], nc, 0), A, B, np.zeros((nc, 4)), np.sqrt(r), nstart, iters, seed)
    return w, list(zip(xp, xm))

_lib.diam_bodies2.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, _dp, _dp, _dp, _dp, _dp, ctypes.c_double, ctypes.c_int, _dp, ctypes.c_int, ctypes.c_int, ctypes.c_ulonglong, _dp]
def cells_diam2(P, r, Hs, U0=None, nstart=8, iters=20, seed=1, extra_balls=None):
    """As cells_diam; U0 (nc, k, 4) initial directions per cell (e.g. previous worst pairs)."""
    Cb = [np.zeros(4)] + list(P); r2 = [r] + [1.0] * len(P)
    if extra_balls is not None:
        for c, q in extra_balls: Cb.append(c); r2.append(q)
    Cb = np.array(Cb, float); r2 = np.array(r2, float); nc = len(Hs)
    A = np.ascontiguousarray(np.stack([h[0] for h in Hs]), float); B = np.ascontiguousarray(np.stack([h[1] for h in Hs]), float)
    C = np.ascontiguousarray(np.repeat(Cb[None], nc, 0)); R2 = np.ascontiguousarray(np.repeat(r2[None], nc, 0))
    if U0 is None: U0 = np.zeros((nc, 0, 4))
    U0 = np.ascontiguousarray(U0, float); k = U0.shape[1]; out = np.zeros((nc, 9))
    _lib.diam_bodies2(nc, len(r2), B.shape[1], _p(C), _p(R2), _p(A), _p(B), _p(np.zeros((nc, 4))), float(np.sqrt(r)), k, _p(U0), int(nstart), int(iters), int(seed), out.ctypes.data_as(_dp))
    return out[:, 0], out[:, 1:5], out[:, 5:9]

_lib.maxdist2.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, _dp, _dp, _dp, _dp, _dp, _dp, _dp, ctypes.c_double, ctypes.c_int, ctypes.c_int, ctypes.c_ulonglong, _dp]
def pad(H, nh):
    A, b = H; k = len(b)
    if k == nh: return A, b
    return np.vstack([A, np.zeros((nh - k, 4))]), np.r_[b, np.ones(nh - k)]
def maxdist_pieces(P, r, jobs, nstart=8, iters=25, seed=1):
    """jobs: list of (HA, HB) halfspace sets (A (k,4), b (k,)); both bodies inside Omega5. Returns maxdist (n,), x (n,4), y (n,4)."""
    Cb = np.vstack([np.zeros(4), P]); r2 = np.r_[r, np.ones(len(P))]; n = len(jobs)
    nh = max(max(len(h[0][1]), len(h[1][1])) for h in jobs)
    AA = np.zeros((n, nh, 4)); BA = np.zeros((n, nh)); AB = np.zeros((n, nh, 4)); BB = np.zeros((n, nh))
    for k, (ha, hb) in enumerate(jobs):
        a1, b1 = pad(ha, nh); a2, b2 = pad(hb, nh); AA[k], BA[k], AB[k], BB[k] = a1, b1, a2, b2
    C = np.ascontiguousarray(np.repeat(Cb[None], n, 0)); R2 = np.ascontiguousarray(np.repeat(r2[None], n, 0)); out = np.zeros((n, 9))
    _lib.maxdist2(n, len(r2), nh, _p(C), _p(R2), _p(AA), _p(BA), _p(AB), _p(BB), _p(np.zeros((n, 4))), float(np.sqrt(r)), int(nstart), int(iters), int(seed), out.ctypes.data_as(_dp))
    return out[:, 0], out[:, 1:5], out[:, 5:9]
