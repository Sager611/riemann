import sys, time, ctypes, numpy as np
sys.path.insert(0, 'Borsuk/agents/t4dep')
import t4dlib
from t4dlib import *
cnt = (ctypes.c_long * 4)()
U = starts(20, 1)
X, r, lam = tet([0.88] * 6); P = np.c_[X, np.zeros(4)]
cen, r2, A0, b0 = omega_parts(X, r)
C = -0.24
t = time.time()
cap = Body(cen, r2, np.vstack([A0, [[0, 0, 0, 1.0]]]), np.r_[b0, C]).diam(U)
t4dlib._lib.t4d_counters(cnt)
print('cap', cap[0], 'time', time.time() - t, 'support calls', cnt[0], 'newton', cnt[1], 'dn iters', cnt[2])
print(np.round(cap[1][:, 0], 6))
