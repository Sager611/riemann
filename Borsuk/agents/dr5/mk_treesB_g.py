import os as _paths_os
import sys
lines = [l for l in open((_paths_os.environ.get('RIEMANN_PATH_F32C23AC29', 'input-f32c23ac29.txt'))).read().splitlines() if l.strip()]
out = []
for l in lines:
    pk = l.split(' t ')[1].split()[3]; log = l.split('> ')[1].split()[0]
    out.append('grep -q leaves %s 2>/dev/null && test -s %s || %s' % (log, pk, l))
open('Borsuk/agents/dr5/treesB_tasks_g.txt', 'w').write('\n'.join(out) + '\n'); print(len(out)); print(out[0][:200])

