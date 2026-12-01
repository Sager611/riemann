import sys, numpy as np, math
sys.path.insert(0, 'Borsuk/agents/p7cert')
from p7c import *
r0 = 0.3914; dmax = (2 - 5 * r0) / (3 * r0 - 1)
s = np.zeros(10); s[4] = dmax
E, M, eps, lam, r = cell_data_s(s)
wv, U = np.linalg.eigh(E); T = U @ np.diag(wv ** -0.5) @ U.T
v0 = np.array([0.99609375, 0.53515625, 0.99609375, 1.0]); ax = 3; sig = 0.00390625
c0 = T @ v0
for sg in (1, -1):
    a, nu, th, val = support(M, lam, r, sg * c0)
    print('sign', sg, 'a', a, 'nu', nu, 'theta', th, 'val', val)
sp, ap, vp = solve_dir(M, lam, r, c0); sm, am, vm = solve_dir(M, lam, r, -c0)
print('Zp', sp[2], 'Zm', sm[2])
h = np.zeros(10)
print(patch_bound(s, h, T, v0, ax, sig, sp, sm, ret_parts=True))
print(patch_bound(s, h, T, v0, ax, 0.0, sp, sm, ret_parts=True))
