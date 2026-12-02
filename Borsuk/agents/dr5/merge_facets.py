"""Merge facet-wise tree pickles of one (slice, cell) into one certificate pickle (agent dr5).  Usage: merge_facets.py OUT.pkl IN1.pkl ..."""
import sys, pickle, numpy as np
ds = [pickle.load(open(f, 'rb')) for f in sys.argv[2:]]
base = ds[0]
for d in ds[1:]:
    assert np.array_equal(d['Q']['A'], base['Q']['A']) and np.array_equal(d['Q']['b'], base['Q']['b']), 'Q rows differ'
    assert np.array_equal(d['Tint'], base['Tint']) and np.array_equal(d['W0'], base['W0']) and np.array_equal(d['Wm'], base['Wm']), 'T or rule differ'
    assert np.array_equal(d['Q']['ylo'], base['Q']['ylo']) and np.array_equal(d['Q']['yhi'], base['Q']['yhi']), 'box differs'
out = []; psd = []; seen = set(); leaves = 0
for d in ds:
    out += d['out']; leaves += d['info']['leaves']
    for v in d['Q']['psd']:
        k = tuple(np.round(v, 12))
        if k not in seen: seen.add(k); psd.append(v)
info = dict(base['info']); info['leaves'] = leaves; info['fails'] = sum(d['info']['fails'] for d in ds); info['facets'] = sum([list(d['info'].get('facets', ())) for d in ds], [])
Q = dict(base['Q']); Q['psd'] = psd
pickle.dump({'info': info, 'out': out, 'Tint': base['Tint'], 'Q': Q, 'rule': base['rule'], 'W0': base['W0'], 'Wm': base['Wm'], 'slice': base['slice']}, open(sys.argv[1], 'wb'))
print('merged', len(ds), 'facets', info['facets'], 'leaves', leaves, 'fails', info['fails'], 'psd', len(psd))

