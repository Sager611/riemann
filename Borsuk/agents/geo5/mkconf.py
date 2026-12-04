"""mkconf.py (agent geo5): configuration JSONs {P, r, lam} (sep1_cegar.py format) from the best realisations of result files.
Usage: mkconf.py OUTDIR NTOP FILES..."""
import sys, json, os
import numpy as np
sys.path.insert(0, '.')
outdir, ntop = sys.argv[1], int(sys.argv[2]); R = []
for f in sys.argv[3:]:
    for l in open(f):
        r = json.loads(l)
        if r.get('best_t') is not None: R.append(r)
R.sort(key=lambda r: -r['best_t'])
os.makedirs(outdir, exist_ok=True)
for i, r in enumerate(R[:ntop]):
    z = np.array(r['z']); P = z[:20].reshape(5, 4); lam = z[20:25]; rr = float(z[25])
    D = np.sqrt(((P[:, None] - P[None]) ** 2).sum(2)); dmin = D[np.triu_indices(5, 1)].min()
    json.dump({'P': P.tolist(), 'r': rr, 'lam': lam.tolist(), 'dmin': float(dmin), 'src_t': r['best_t'], 'k': r['k'], 'F': r['F'], 'edges': r['edges'], 'X': z[26:26 + 4 * r['k']].tolist()},
              open(os.path.join(outdir, 'c%02d.json' % i), 'w'))
    print(i, 'k', r['k'], 't %.4f' % r['best_t'], 'r %.4f' % rr, 'dmin %.4f' % dmin, 'lam', np.round(lam, 3))

