import json, sys
BAND = sys.argv[1]
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
lines = []; rules = {}
for sl in SL:
    a, b = sl.split()
    try: J = json.load(open('Borsuk/agents/dr5/aws/pilot%s/tune_%s_%s.json' % (BAND, a, b)))
    except FileNotFoundError: print('no tune for', sl); continue
    x = [round(v * 4096) / 4096 for v in J['x']]; xs = ','.join(repr(v) for v in x); rules[sl] = x
    for cell in range(5):
        lines.append('DR5_BAND=%s $PY Borsuk/agents/dr5/slice_run.py %s %s Borsuk/agents/dr5/out/agg%s_%s_%s.npz %s t %d 30000 1 Borsuk/agents/dr5/aws/trees%s/tree_%s_%s_c%d.pkl > Borsuk/agents/dr5/aws/trees%s/tree_%s_%s_c%d.log 2>&1' % (BAND, a, b, BAND, a, b, xs, cell, BAND, a, b, cell, BAND, a, b, cell))
open('Borsuk/agents/dr5/trees%s_tasks.txt' % BAND, 'w').write('\n'.join(lines) + '\n'); json.dump(rules, open('Borsuk/agents/dr5/rules_%s.json' % BAND, 'w'), indent=1); print(len(lines))

