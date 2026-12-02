import numpy as np, sys
E5 = np.eye(5) - 0.2; U, S_, Vt = np.linalg.svd(E5); V5 = U[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)   # machine V5 (as used by the runs)
R = np.sqrt(1/3); ang = np.radians([90, 210, 330]); CT = np.c_[R*np.cos(ang), R*np.sin(ang), np.zeros((3, 2))]
T = float(sys.argv[1])
for pair in sys.argv[2:]:
    bf, ff = pair.split(':'); A = np.load(bf); F = np.load(ff)
    n2 = (A*A).sum(1); D2 = n2[:, None] + n2[None] - 2*A@A.T; blocked = 0
    for Q in F:
        S = A @ (V5 @ Q.T).T; mx = S.max(1, keepdims=True); inc = S >= mx - 1e-12
        blocked += any(len(I) > 1 and D2[np.ix_(I, I)].max() >= T*T - 1e-12 for I in (np.flatnonzero(inc[:, k]) for k in range(5)))
    print(bf.split('/')[-1], 'contacts', np.allclose(A[:3], CT), 'max|x|^2-1/3 %.1e maxd2-1 %.1e' % (n2.max()-1/3, D2.max()-1), 'blocked %d/%d' % (blocked, len(F)))
