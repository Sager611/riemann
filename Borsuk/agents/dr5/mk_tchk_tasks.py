import glob, json, os
lines = []
for f in sorted(glob.glob('Borsuk/agents/dr5/aws/trees/tree_*.pkl')):
    tag = os.path.basename(f)[5:-4]           # e.g. 0.26_0.3_c0
    a, b, c = tag.split('_')
    lines.append('$PY Borsuk/agents/dr5/tree_check.py %s Borsuk/agents/dr5/out/agg_%s_%s.npz > Borsuk/agents/dr5/aws/tchk/%s.out 2>&1' % (f, a, b, tag))
open('Borsuk/agents/dr5/tchk_tasks.txt', 'w').write('\n'.join(lines) + '\n'); print(len(lines))

