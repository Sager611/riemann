import json, sys
from collections import defaultdict
R = []
for f in sys.argv[1:]:
    for l in open(f): R.append(json.loads(l))
by = defaultdict(list)
for r in R:
    if r['best_t'] is None: continue
    common = set(range(5))
    for f in r['F']: common &= set(f)
    sizes = sorted(len(f) for f in r['F'])
    key = (r['k'], r.get('m', 5), len(common), sum(1 for s in sizes if s >= 3), sum(1 for s in sizes if s <= 1))
    by[key].append(r['best_t'])
print('(k, m, |common|, #vertices with |F|>=3, #vertices with |F|<=1): n, max t, median t')
for key in sorted(by):
    v = sorted(by[key]); print(key, len(v), '%.4f' % v[-1], '%.4f' % v[len(v) // 2])

