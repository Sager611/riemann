#!/usr/bin/env python3
"""Export the worst adversary configurations of crux_adv5 runs (aws/out/adv5_*.json) to pair/ as plain JSON for cex4:
{r, rule, part, side, wreg?, value, contacts P (5x4), weights, a_plus, a_minus, x, y, unit_pairs}."""
import json, glob, os, numpy as np
best = {}
for f in glob.glob('aws/out/adv5_*.json'):
    d = json.load(open(f)); key = (d['r'], d['rule'], d['part'])
    if key not in best or d['val'] > best[key][0]: best[key] = (d['val'], f, d)
os.makedirs('pair', exist_ok=True); n = 0
for (r, rule, part), (val, f, d) in sorted(best.items()):
    if val < 0.99: continue
    z = np.array(d['z']); P = z[:20].reshape(5, 4); lam = z[20:25]; a = z[25:29]; x = z[29:33]; y = z[33:37]
    # frame normal used by the rule (as in crux_adv5.normal); recompute for the record
    out = {'who': 'crux', 'r': r, 'rule': rule, 'part': part, 'side': d.get('side'), 'value_max_xy': round(val, 6),
           'contacts': P.tolist(), 'weights': lam.tolist(), 'a_plus': a.tolist(), 'x': x.tolist(), 'y': y.tolist(),
           'note': 'all listed points pairwise <= 1 except x-y; |x - y| = value > 1 means a unit pair exists in the part (part convex)'}
    json.dump(out, open('pair/worst_%s_%s_p%d.json' % (rule.replace(':', ''), r, part), 'w'), indent=1); n += 1
print('exported', n)
