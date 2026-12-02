import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
import slicetree as stt
from slicetree import *
from dr5lib import D0P7
G = np.load('Borsuk/agents/dr5/out/agg_0.26_0.3.npz'); T0, T1 = 0.26, 0.3
DIRS = np.load('Borsuk/agents/dr5/out/dirs3.npy')
A = [np.r_[d, 0.0] for d in DIRS]; b = list(G['beta'] + 1e-7)
A.append(np.r_[-np.ones(10), 0.0]); b.append(-D0P7)
bounds = [(0, 0.92)] * 10 + [(3/8, float(G['rmax']) + 1e-7)]; bounds[0] = (T0, T1)
Q = QPoly(np.array(A), np.array(b), bounds); Q.tighten()
x = [0.3005, 0.2423, 0.06481, 0.01288, -0.04771]; BH, BL, GL, KAP, K0 = x
W0 = np.zeros(5); W0[0] = W0[1] = K0; Wm = np.zeros((5, 11)); Dm = np.zeros((5, 11))
for k, (p, q) in enumerate(PR): Dm[p, k] = 1; Dm[q, k] = 1
for h in (2, 3, 4): Wm[h] = BH * Dm[h]
for l in (0, 1): Wm[l] = BL * (Dm[0] + Dm[1]) / 2 + GL * Dm[l]; Wm[l, 0] += KAP
rng = np.random.default_rng(1); pts = []
for t in range(8):
    g = np.zeros(11); g[:10] = rng.normal(size=10); v, y = Q.lpmax(0.0, g)
    if y is not None: pts.append(y)
yref = np.mean(pts, 0)
F = Frame(1, W0, Wm, False); E, _, _, _ = F.at(yref); L = np.linalg.cholesky(E)
u = rng.normal(size=4); xx = np.linalg.solve(L.T, u / np.linalg.norm(u))
Ys = [yref]; z = None
for it in range(25):
    z = minimax(F, Ys, xx, [rhs_exact(F, xx, xx, y) for y in Ys], z)
    val, ys = lp_value(F, Q, xx, xx, z)
    # true value at ys with optimal multipliers for ys alone
    zs = minimax(F, [ys], xx, [rhs_exact(F, xx, xx, ys)], None)
    print(it, 'minimax(S) %.5f  LP %.5f  |S| %d  true-at-y* %.5f' % (z[-1], val, len(Ys), zs[-1]))
    if val <= z[-1] + 1e-6: break
    Ys = Ys + [ys]

