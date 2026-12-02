import json, glob, re, sys
jobf = sys.argv[1] if len(sys.argv) > 1 else 'jobs_p2.txt'
jobs = {}
for l in open(jobf):
    f = l.split()
    if len(f) >= 7: jobs[int(f[2])] = {'r': float(f[0]), 'part': int(f[3]), 'side': int(f[4]), 'wreg': f[5], 'rule': f[6]}
rows = []
for fn in glob.glob('aws/out/adv5_*.json'):
    m = re.search(r'_(\d+)\.json$', fn); sd = int(m.group(1))
    if sd not in jobs: continue
    d = json.load(open(fn)); j = jobs[sd]
    lam = d['z'][20:25]
    rows.append((j['r'], j['rule'], j['wreg'], j['side'], j['part'], d['val'], [round(v, 3) for v in lam]))
from collections import defaultdict
T = defaultdict(list)
for r, rule, wreg, side, part, val, lam in rows: T[(r, rule, wreg)].append((part, side, val, lam))
for k in sorted(T):
    v = sorted(T[k]); mx = max(x[2] for x in v)
    print(k, 'MAX %.4f' % mx, ' '.join('p%d%s:%.4f' % (p, '+' if s > 0 else '-', val) for p, s, val, lam in v))
