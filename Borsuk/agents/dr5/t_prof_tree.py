import sys, time, signal, cProfile, pstats, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicetree import *
import qbuild
G = np.load('Borsuk/agents/dr5/out/agg_0_0.26.npz'); QD = qbuild.build('0', '0.26', G)
Q = QPoly(QD['A'], QD['b'], QD['bounds']); t0 = time.time(); Q.tighten(); print('tighten', round(time.time() - t0, 1), 'npsd', len(Q.psd), flush=True)
BH, BL, GL, KAP, K0 = 0.240234375, 0.197021484375, 0.1337890625, 0.020263671875, -0.069580078125
W0 = np.zeros(5); W0[0] = W0[1] = K0; Wm = np.zeros((5, 11)); Dm = np.zeros((5, 11))
for k, (p, q) in enumerate(PR): Dm[p, k] = 1; Dm[q, k] = 1
for h in (2, 3, 4): Wm[h] = BH * Dm[h]
for l in (0, 1): Wm[l] = BL * (Dm[0] + Dm[1]) / 2 + GL * Dm[l]; Wm[l, 0] += KAP
rng = np.random.default_rng(1); pts = []
for t in range(8):
    g = np.zeros(11); g[:10] = rng.normal(size=10); v, y = Q.lpmax(0.0, g)
    if y is not None: pts.append(y)
yref = np.mean(pts, 0)
tr = Tree(Q, int(sys.argv[1]), W0, Wm, False, yref, minh=2.0**-9, maxleaves=100000)
class Stop(Exception): pass
def h(*a): raise Stop()
signal.signal(signal.SIGALRM, h); signal.alarm(int(sys.argv[2]))
# instrument corner_ok
calls = [0, 0.0]; orig = tr.corner_ok
def co(x, d0, zh):
    t = time.time(); r = orig(x, d0, zh); calls[0] += 1; calls[1] += time.time() - t; return r
tr.corner_ok = co
pr = cProfile.Profile(); pr.enable()
try: tr.run(facets=(0,))
except Stop: pass
pr.disable()
print('leaves', tr.nleaf, 'out tokens', len(tr.out), 'corner calls', calls[0], 'avg s', round(calls[1] / max(calls[0], 1), 3), 'npsd', len(Q.psd), 'nY', len(tr.Ys), 'cache', len(tr.cache))
print('tokens', [t[0] for t in tr.out][:60])
pstats.Stats(pr).sort_stats('cumtime').print_stats(14)
