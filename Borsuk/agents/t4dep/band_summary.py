import json, glob, sys, os
d = sys.argv[1]; tot = ok = 0; rows = []
for f in sorted(glob.glob(os.path.join(d, 'band_*.jsonl'))):
    ci = int(f.rsplit('_', 1)[1].split('.')[0]); recs = [json.loads(l) for l in open(f)]
    leaves = [r for r in recs if r.get('ok')]; fails = [r for r in recs if not r.get('ok')]
    rows.append((ci, len(recs), len(leaves), max([r['num'] for r in recs]), min([r['num'] for r in recs]), [r['tag'] for r in fails]))
for r in rows: print('cone %2d  nodes %2d  certified %2d  num max %.5f min %.5f  failed nodes %s' % r)
print('cones with files', len(rows))
