# Greedy maximal spherical sets T (angular diameter <= 120 deg) on the sphere of radius 1/sqrt3 containing the unit
# triangle; fail fraction of random apex-0 regular simplex fans on T (pairs at distance >= 1 - tol in one cone).
import os as _paths_os
import numpy as np, json, sys, ctypes
sys.path.insert(0, 'Borsuk/code')
from p6_survey import d2
from p6_cones import SIMP
rng = np.random.default_rng(int(sys.argv[1])); R = 1 / np.sqrt(3); tol = 0.003
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def rand_rot4():
    Q, Rr = np.linalg.qr(rng.normal(size=(4, 4))); Q = Q @ np.diag(np.sign(np.diag(Rr)))
    if np.linalg.det(Q) < 0: Q[:, 0] = -Q[:, 0]
    return Q
def fail_fraction(S, trials=3000):
    S = np.ascontiguousarray(S.astype(np.float32)); n = len(S); I, J = [], []
    for i0 in range(0, n, 500):
        dd = d2(S[i0:i0 + 500], S); a, b = np.nonzero(dd >= (1 - tol) ** 2); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32))
    I, J = np.ascontiguousarray(np.concatenate(I)), np.ascontiguousarray(np.concatenate(J)); alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8); c = np.zeros(4); bad = 0
    for t in range(trials):
        E = np.ascontiguousarray(SIMP @ rand_rot4().T, dtype=np.float64)
        bad += lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab)) >= 0
    return bad / trials, len(I)
Ph = np.array([[1, 0, 0, 0], [-0.5, np.sqrt(3) / 2, 0, 0], [-0.5, -np.sqrt(3) / 2, 0, 0]])
for run in range(8):
    C = rng.normal(size=(40000, 4)); C /= np.linalg.norm(C, axis=1, keepdims=True)
    mode = run % 4
    if mode == 1:   # bias towards one small sphere (W1-like)
        C = C[np.argsort(np.abs(C @ Ph[0] + 0.5))]
    elif mode == 2: # bias towards the orthogonal plane
        C = C[np.argsort(np.abs(C[:, 0]) + np.abs(C[:, 1]))]
    elif mode == 3: # bias: points at 120 deg from many triangle points
        C = C[np.argsort(np.min(np.abs(C @ Ph.T + 0.5), 1))]
    T = list(Ph); Ta = np.array(T)
    for c in C:
        if np.all(Ta @ c >= -0.5): T.append(c); Ta = np.array(T)
    Ta = np.array(T) * R
    ff = fail_fraction(Ta)
    print(json.dumps({'run': run, 'mode': mode, 'points': len(Ta), 'fail_fraction': round(ff[0], 4), 'unit_pairs': ff[1]}), flush=True)
