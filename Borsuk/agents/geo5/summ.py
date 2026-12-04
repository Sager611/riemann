import json, sys, glob
from collections import defaultdict
files = sys.argv[1:]
R = []
for f in files:
    for l in open(f):
        try: R.append(json.loads(l))
        except Exception: pass
best = defaultdict(lambda: (-9, None))
cnt = defaultdict(int); none = 0
for r in R:
    if r['best_t'] is None: none += 1; continue
    key = (r['k'], r.get('m', 5)); cnt[key] += 1
    if r['best_t'] > best[key][0]: best[key] = (r['best_t'], r)
print('records', len(R), 'no feasible start', none)
for key in sorted(best):
    t, r = best[key]
    print(key, 'n', cnt[key], 'best t %.5f tau %.4f' % (t, (0.9801 + t) ** 0.5), 'F', r['F'], 'E', r['edges'], 'r %.4f' % r['r'], 'lam', [round(x, 3) for x in r['lam']])
R2 = sorted([r for r in R if r['best_t'] is not None], key=lambda r: -r['best_t'])
print('top 12:')
for r in R2[:12]: print(r['k'], r.get('m', 5), '%.4f' % r['best_t'], r['F'], r['edges'], '%.4f' % r['r'], [round(x, 3) for x in r['lam']])

