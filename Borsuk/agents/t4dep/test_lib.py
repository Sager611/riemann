import sys, time, numpy as np
sys.path.insert(0, 'Borsuk/agents/t4dep')
from t4dlib import *
U = starts(60, 1)
for qq in [0.88, 0.853333]:
    X, r, lam = tet([qq] * 6); P = np.c_[X, np.zeros(4)]
    cen, r2, A0, b0 = omega_parts(X, r)
    for C in [-0.26, -0.24, -0.22]:
        t = time.time()
        cap = Body(cen, r2, np.vstack([A0, [[0, 0, 0, 1.0]]]), np.r_[b0, C]).diam(U)[0]
        cyl = []
        for i in range(4):
            A = [A0[0], [0, 0, 0, -1.0]] + [np.r_[P[j] - P[i]] for j in range(4) if j != i]
            b = [b0[0], -C] + [0.0] * 3
            cyl.append(Body(cen, r2, np.array(A), np.array(b)).diam(U)[0])
        print(round(r, 5), C, 'cap', round(cap, 5), 'cyl', np.round(cyl, 5), 'time', round(time.time() - t, 3))
