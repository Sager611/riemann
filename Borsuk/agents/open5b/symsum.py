import json, glob, sys
for f in sorted(glob.glob('Borsuk/agents/open5b/aws/sym_*.jsonl'), key=lambda s: float(s.split('_')[-1][:-6])):
    L = [json.loads(l) for l in open(f)]
    keys = ['+1+1', '+1-1', '-1+1', '-1-1']
    allb = [x for x in L if all(x[k] >= 1 - 1e-6 for k in keys)]
    alb = [x for x in L if x['+1+1'] >= 1 - 1e-6]
    best_all = max(allb, key=lambda x: x['d']) if allb else None
    others = {k: sum(x[k] >= 1 - 1e-6 for x in L) for k in keys}
    print(f.split('/')[-1], 'n', len(L), 'blocked counts', others, 'all4', len(allb),
          'max d all4', (best_all['d'], best_all['a'], best_all['c'], best_all['lam_min']) if best_all else None,
          'max d aligned', max((x['d'] for x in alb), default=None))

