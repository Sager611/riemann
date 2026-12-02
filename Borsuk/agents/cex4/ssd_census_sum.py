import json, glob, collections
recs = []
for f in glob.glob('Borsuk/agents/cex4/aws/ssd_chunk_*.thmE.jsonl'):
    for l in open(f):
        try: recs.append(json.loads(l))
        except: pass
ok = [r for r in recs if r.get('penalty', 1) < 1e-12]
bad = [r for r in recs if r.get('penalty', 1) >= 1e-12]
mono = [r for r in ok if r.get('monochromatic_edges', 0) > 0]
degen = [r for r in ok if r.get('degenerate', 0) > 0]
print('total', len(recs), 'virtual edge found', len(ok), 'not found', len(bad), 'with degenerate points', len(degen), 'colouring improper', len(mono))
byN = collections.defaultdict(lambda: [0, 0])
for r in recs:
    n = r['N']; byN[n][0] += 1; byN[n][1] += (r.get('penalty', 1) < 1e-12 and r.get('degenerate', 0) == 0 and r.get('monochromatic_edges', 1) == 0)
print('by N (total, Theorem E applies):', dict(sorted(byN.items())))
import numpy as np
pens = sorted(r['penalty'] for r in bad)
print('penalties of failures (min, median, max):', pens[0] if pens else None, pens[len(pens)//2] if pens else None, pens[-1] if pens else None)
