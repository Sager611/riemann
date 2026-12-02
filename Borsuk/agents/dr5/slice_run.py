"""Per-slice LP-method pilot / tree generation on the rigorous cover polytope Q_j (agent dr5; float generator).
Usage: slice_run.py T0 T1 AGG.npz BH,BL,GL,KAP,K0 MODE CELL ARG SEED OUT
  MODE = 'v': sample ARG directions, report max V per cell (CELL = comma list);  MODE = 't': full tree for CELL, ARG = max leaves."""
import sys, json, time, pickle, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicetree import *
from dr5lib import D0P7
a = sys.argv; T0, T1 = float(a[1]), float(a[2]); G = np.load(a[3]); x = [float(v) for v in a[4].split(',')]; MODE = a[5]
import qbuild
QD = qbuild.build(a[1], a[2], G)
Q = QPoly(QD['A'], QD['b'], QD['bounds']); Q.tighten()
BH, BL, GL, KAP, K0 = x
W0 = np.zeros(5); W0[0] = W0[1] = K0; Wm = np.zeros((5, 11)); Dm = np.zeros((5, 11))
for k, (p, q) in enumerate(PR): Dm[p, k] = 1; Dm[q, k] = 1
for h in (2, 3, 4): Wm[h] = BH * Dm[h]
for l in (0, 1): Wm[l] = BL * (Dm[0] + Dm[1]) / 2 + GL * Dm[l]; Wm[l, 0] += KAP
rng = np.random.default_rng(int(a[8]))
pts = []
for t in range(8):
    g = np.zeros(11); g[:10] = rng.normal(size=10); v, y = Q.lpmax(0.0, g)
    if y is not None: pts.append(y)
yref = np.mean(pts, 0)
if MODE == 'd':
    import subprocess
    import os; p = subprocess.Popen([os.environ.get('CELLDIAM', 'Borsuk/agents/dr5/bin/celldiam')], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
    p.stdin.write('1000000000 0 8\n')
    def Wof(y): return W0 + Wm @ y
    cell = int(a[6]); F = Frame(cell, W0, Wm, False); E, _, _, _ = F.at(yref); L = np.linalg.cholesky(E); Ys = [yref]
    for t in range(int(a[7])):
        u = rng.normal(size=4); xx = np.linalg.solve(L.T, u / np.linalg.norm(u))
        v, z, Ys2 = kelley(F, Q, xx, xx, Ys[-8:])
        if z is None: continue
        val, ys = lp_value(F, Q, xx, xx, z)
        s = ys[:10]; Ey = F.at(ys)[0]; ev = np.linalg.eigvalsh(Ey).min()
        p.stdin.write(' '.join('%.12f' % q for q in s) + ' ' + ' '.join('%.12f' % q for q in Wof(ys)) + '\n'); p.stdin.flush()
        o = p.stdout.readline().split()
        print('V %.4f  celldiam(y*) %s  minEig(E) %.4f  r %.4f  s %s' % (v, o[1 + cell] if o[0] != 'nan' else 'nan', ev, ys[10], np.round(s, 3).tolist()))
        Ys = Ys2
elif MODE == 'v':
    out = {'slice': [T0, T1], 'rule': x}
    for cell in [int(c) for c in a[6].split(',')]:
        F = Frame(cell, W0, Wm, False); E, _, _, _ = F.at(yref); L = np.linalg.cholesky(E); vals = []; t0 = time.time(); Ys = [yref]
        for t in range(int(a[7])):
            u = rng.normal(size=4); xx = np.linalg.solve(L.T, u / np.linalg.norm(u))
            v, z, Ys = kelley(F, Q, xx, xx, Ys[-8:])
            vals.append(v)
        vals = np.array(vals); out['cell%d' % cell] = [round(float(vals.max()), 4), round(float(np.quantile(vals, .9)), 4), round((time.time() - t0) / len(vals), 3)]
    print(json.dumps(out))
else:
    cell = int(a[6]); tr = Tree(Q, cell, W0, Wm, False, yref, minh=2.0**-9, maxleaves=int(a[7]))
    import os
    FAC = tuple(int(v) for v in os.environ.get('DR5_FACETS', '0,2,4,6').split(','))
    info = tr.run(facets=FAC); info.update({'slice': [T0, T1], 'rule': x, 'facets': FAC}); print(json.dumps(info))
    PS = Q.kept_psd() if os.environ.get('DR5_PRUNE', '1') == '1' else Q.psd; info['npsd_kept'] = len(PS)
    pickle.dump({'info': info, 'out': tr.out, 'Tint': tr.Tint, 'Q': {'A': Q.A, 'b': Q.b, 'bounds': Q.bounds, 'psd': PS, 'ylo': Q.ylo, 'yhi': Q.yhi},
                 'rule': x, 'W0': W0, 'Wm': Wm, 'slice': (T0, T1)}, open(a[9], 'wb'))






