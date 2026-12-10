import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys, time, numpy as np, cProfile, pstats
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicetree import *
import qbuild
G = np.load('Borsuk/agents/dr5/out/agg_0_0.26.npz'); QD = qbuild.build('0', '0.26', G)
Q = QPoly(QD['A'], QD['b'], QD['bounds']); t0 = time.time(); Q.tighten(); print('tighten', round(time.time() - t0, 1), 'npsd', len(Q.psd))
x = [0.240234375, 0.197021484375, 0.1337890625, 0.020263671875, -0.069580078125]; BH, BL, GL, KAP, K0 = x
W0 = np.zeros(5); W0[0] = W0[1] = K0; Wm = np.zeros((5, 11)); Dm = np.zeros((5, 11))
for k, (p, q) in enumerate(PR): Dm[p, k] = 1; Dm[q, k] = 1
for h in (2, 3, 4): Wm[h] = BH * Dm[h]
for l in (0, 1): Wm[l] = BL * (Dm[0] + Dm[1]) / 2 + GL * Dm[l]; Wm[l, 0] += KAP
rng = np.random.default_rng(1); pts = []
for t in range(8):
    g = np.zeros(11); g[:10] = rng.normal(size=10); v, y = Q.lpmax(0.0, g)
    if y is not None: pts.append(y)
yref = np.mean(pts, 0); print('npsd after pts', len(Q.psd))
F = Frame(0, W0, Wm, False); E, _, _, _ = F.at(yref); L = np.linalg.cholesky(E)
def run():
    Ys = [yref]
    for t in range(3):
        u = rng.normal(size=4); xx = np.linalg.solve(L.T, u / np.linalg.norm(u))
        t1 = time.time(); v, z, Ys = kelley(F, Q, xx, xx, Ys[-8:]); print('dir', t, 'V', round(v, 5), 'nY', len(Ys), 'npsd', len(Q.psd), 't', round(time.time() - t1, 1))
cProfile.run('run()', (_paths_os.path.join(_paths_tmp(), 'dr5_prof')))
p = pstats.Stats((_paths_os.path.join(_paths_tmp(), 'dr5_prof'))); p.sort_stats('cumtime').print_stats(12)

