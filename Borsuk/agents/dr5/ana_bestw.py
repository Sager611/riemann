import json, sys, numpy as np
rows = [json.loads(l) for f in sys.argv[1:] for l in open(f)]
S = np.array([r['s'] for r in rows]); f25 = np.array([r['f25'][0] for r in rows]); fb = np.array([r['fbest'][0] for r in rows]); W = np.array([r['Wbest'] for r in rows])
print('n', len(rows))
print('powd1/4 max-diam: max %.4f  q90 %.4f  med %.4f' % (f25.max(), np.quantile(f25, .9), np.median(f25)))
print('best    max-diam: max %.4f  q90 %.4f  med %.4f' % (fb.max(), np.quantile(fb, .9), np.median(fb)))
o = np.argsort(-fb)
for i in o[:12]:
    r = rows[i]; print('fb %.4f f25 %.4f s34 %.3f s=%s W=%s' % (fb[i], f25[i], r['s'][9], np.round(r['s'], 3).tolist(), r['Wbest']))
# relation of best light weights to s
D = np.zeros((len(S), 5))
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
for k, (a, b) in enumerate(PR): D[:, a] += S[:, k]; D[:, b] += S[:, k]
Wl = W[:, 3:5]; print('corr W3 vs D3', np.corrcoef(Wl[:, 0], D[:, 3])[0, 1], 'W4 vs D4', np.corrcoef(Wl[:, 1], D[:, 4])[0, 1])
X = np.c_[np.ones(len(S)), S]
for a in range(1, 5):
    c, *_ = np.linalg.lstsq(X, W[:, a], rcond=None); res = W[:, a] - X @ c
    print('W%d affine fit resid std %.4f  coef %s' % (a, res.std(), np.round(c, 3).tolist()))

