import numpy as np, sys
A = np.load(sys.argv[1]); F = np.load(sys.argv[2]); T = float(sys.argv[3])
s5_ = np.sqrt(5); V5 = np.vstack([s5_ / 2 * np.eye(4) + (1 - s5_) / 8, -0.5 * np.ones((1, 4))])   # closed-form regular simplex (machine independent)
R = np.sqrt(1/3); ang = np.radians([90, 210, 330]); CT = np.c_[R*np.cos(ang), R*np.sin(ang), np.zeros((3, 2))]
n2 = (A*A).sum(1); D2 = n2[:, None] + n2[None] - 2*A@A.T
print('contacts ok', np.allclose(A[:3], CT), ' max |x|^2-1/3 %.2e' % (n2.max()-1/3), ' max d2-1 %.2e' % (D2.max()-1))
blocked = 0
for Q in F:
    Uq = Q if Q.shape == (5, 4) else V5 @ Q.T
    S = A @ Uq.T; mx = S.max(1, keepdims=True)
    inc = S >= mx - 1e-12           # closed cells (ties allowed)
    ok = False
    for k in range(5):
        I = np.flatnonzero(inc[:, k])
        if len(I) > 1 and D2[np.ix_(I, I)].max() >= T*T - 1e-12: ok = True; break
    blocked += ok
print('fans blocked: %d / %d' % (blocked, len(F)))
