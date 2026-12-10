import os as _paths_os
import json, sys, numpy as np
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
lines = []; rules = {}
for sl in SL:
    a, b = sl.split()
    try: J = json.load(open('Borsuk/agents/dr5/aws/pilotB/tune_%s_%s.json' % (a, b)))
    except FileNotFoundError: print('no tune for', sl); continue
    x = [round(v * 4096) / 4096 for v in J['x']]; xs = ','.join(repr(v) for v in x); rules[sl] = x
    for cell in range(5):
        lines.append('DR5_BAND=B $PY Borsuk/agents/dr5/slice_run.py %s %s Borsuk/agents/dr5/out/aggB_%s_%s.npz %s t %d 30000 1 Borsuk/agents/dr5/aws/treesB/tree_%s_%s_c%d.pkl > Borsuk/agents/dr5/aws/treesB/tree_%s_%s_c%d.log 2>&1' % (a, b, a, b, xs, cell, a, b, cell, a, b, cell))
open((_paths_os.environ.get('RIEMANN_PATH_F32C23AC29', 'input-f32c23ac29.txt')), 'w').write('\n'.join(lines) + '\n'); json.dump(rules, open('Borsuk/agents/dr5/rules_B.json', 'w'), indent=1); print(len(lines))

