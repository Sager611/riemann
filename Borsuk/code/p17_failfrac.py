# Fraction of uniformly random rotations of the regular simplex fan (apex at the circumcentre 0) that FAIL on a sampled
# set X (some cone contains a pair at distance >= 1 - tol).  Bodies: W1 (4D Reuleaux triangle of revolution), greedy
# crux completions of Omega_3, H(u) completions.
import os as _paths_os
import numpy as np, sys, json, ctypes, runpy
sys.argv = ['x', (_paths_os.environ.get('RIEMANN_PATH_D5BE265329', 'input-d5be265329.json')), '0', '10', '1']
g = runpy.run_path('Borsuk/code/p16_cruxX.py'); d2 = g['d2']
from scipy.spatial.transform import Rotation
rng = np.random.default_rng(11)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
sys.path.insert(0, 'Borsuk/code')
from p6_cones import SIMP
def rand_rot4():
    Q, Rr = np.linalg.qr(rng.normal(size=(4, 4))); Q = Q @ np.diag(np.sign(np.diag(Rr)))
    if np.linalg.det(Q) < 0: Q[:, 0] = -Q[:, 0]
    return Q
def fail_fraction(S, tol=0.002, trials=4000):
    S = np.ascontiguousarray(S.astype(np.float32)); n = len(S); I, J, DD = [], [], []
    for i0 in range(0, n, 500):
        dd = d2(S[i0:i0 + 500], S); a, b = np.nonzero(dd >= (1 - tol) ** 2); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(dd[a[m], b[m]]))
    I, J = np.ascontiguousarray(np.concatenate(I)), np.ascontiguousarray(np.concatenate(J)); alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
    c = np.zeros(4); bad = 0
    for t in range(trials):
        E = np.ascontiguousarray(SIMP @ rand_rot4().T, dtype=np.float64)
        k = lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
        bad += (k >= 0)
    return bad / trials, len(I)
R = 1 / np.sqrt(3)
def reuleaux_boundary(m):
    V = np.array([[R * np.cos(a), R * np.sin(a)] for a in (0, 2 * np.pi / 3, 4 * np.pi / 3)]); pts = []
    for i in range(3):
        c = V[i]; a1 = np.arctan2(*(V[(i + 1) % 3] - c)[::-1]); a2 = np.arctan2(*(V[(i + 2) % 3] - c)[::-1])
        if a2 < a1: a1, a2 = a2, a1
        if a2 - a1 > np.pi: a1, a2 = a2, a1 + 2 * np.pi
        t = rng.uniform(a1, a2, m); pts.append(c + np.c_[np.cos(t), np.sin(t)])
    return np.concatenate(pts)
B2 = reuleaux_boundary(1500); om = rng.normal(size=(len(B2), 3)); om /= np.linalg.norm(om, axis=1, keepdims=True)
W1 = np.c_[B2[:, 0], np.abs(B2[:, 1])[:, None] * om]
print(json.dumps({'body': 'W1', 'fail_fraction': fail_fraction(W1)}), flush=True)
# greedy crux completions
from p6_pd import body, interior
from p6_survey import boundary
rho, P, cuts = body(json.loads(open((_paths_os.environ.get('RIEMANN_PATH_D5BE265329', 'input-d5be265329.json'))).read()))
for s in range(6):
    C = np.concatenate([boundary(rho, P, cuts, 5000, rng), interior(rho, P, cuts, 1250, rng)]); key = np.linalg.norm(C, axis=1) + 0.3 * rng.random(len(C)); C = C[np.argsort(-key)]
    X = list(P); Xa = np.array(X)
    for c_ in C:
        if np.all(((Xa - c_) ** 2).sum(1) <= 1.0): X.append(c_); Xa = np.array(X)
    print(json.dumps({'body': 'crux greedy %d' % s, 'points': len(Xa), 'fail_fraction': fail_fraction(Xa)}), flush=True)
