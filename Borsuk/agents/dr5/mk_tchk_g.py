import glob, os
lines = []
for f in sorted(glob.glob('Borsuk/agents/dr5/aws/trees/tree_*.pkl')):
    tag = os.path.basename(f)[5:-4]; a, b, c = tag.split('_')
    out = 'Borsuk/agents/dr5/aws/tchk/%s.out' % tag
    lines.append('grep -q "CERTIFICATE OK" %s 2>/dev/null || $PY Borsuk/agents/dr5/tree_check.py %s Borsuk/agents/dr5/out/agg_%s_%s.npz > %s 2>&1' % (out, f, a, b, out))
open('Borsuk/agents/dr5/tchk_tasks_g.txt', 'w').write('\n'.join(lines) + '\n'); print(len(lines))

