"""pc.py — ctypes wrapper for bin/libpcell.so (agent open5). NUMERICAL ONLY."""
import ctypes, os, numpy as np
_lib = ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bin', 'libpcell.so'))
_dp = ctypes.POINTER(ctypes.c_double); _ip = ctypes.POINTER(ctypes.c_int)
_lib.pairs_maxdist.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_int, _dp, _dp, _dp, _dp, _dp, _dp, ctypes.c_int, _ip, _ip,
                               ctypes.c_int, ctypes.c_int, ctypes.c_ulonglong, _dp, _dp, _dp]
def _p(a): return a.ctypes.data_as(_dp)
def pad(H, nh):
    A, b = H; k = len(b)
    if k == nh: return A, b
    return np.vstack([A, np.zeros((nh - k, 4))]), np.r_[b, np.ones(nh - k)]
def pieces_maxdist(balls, Hs, hints, pairs, nstart=6, iters=20, seed=1):
    """balls: (C (nb,4), r2 (nb,)); Hs: list of (A, b) per piece; hints: list of (c0 (4,), rad); pairs: list of (i, j).
    Returns D (len(pairs),), XY (len(pairs), 8), feas (npc,), X0 (npc, 4)."""
    C = np.ascontiguousarray(balls[0], float); R2 = np.ascontiguousarray(balls[1], float)
    npc = len(Hs); nh = max(len(h[1]) for h in Hs)
    A = np.zeros((npc, nh, 4)); B = np.zeros((npc, nh))
    for k, h in enumerate(Hs): a, b = pad(h, nh); A[k], B[k] = a, b
    A = np.ascontiguousarray(A); B = np.ascontiguousarray(B)
    c0 = np.ascontiguousarray(np.array([h[0] for h in hints], float)); rad = np.ascontiguousarray(np.array([h[1] for h in hints], float))
    I = np.ascontiguousarray(np.array([p[0] for p in pairs], np.int32)); J = np.ascontiguousarray(np.array([p[1] for p in pairs], np.int32))
    feas = np.zeros(npc); X0 = np.zeros((npc, 4)); out = np.zeros((len(pairs), 9))
    _lib.pairs_maxdist(npc, len(R2), nh, _p(C), _p(R2), _p(A), _p(B), _p(c0), _p(rad), len(pairs), I.ctypes.data_as(_ip), J.ctypes.data_as(_ip),
                       int(nstart), int(iters), int(seed), _p(feas), _p(X0), _p(out))
    return out[:, 0], out[:, 1:9], feas, X0
