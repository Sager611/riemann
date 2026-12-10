import os as _paths_os
import glob, json, re, collections
done = collections.defaultdict(set); fails = collections.defaultdict(list)
for f in glob.glob('Borsuk/agents/dr5/aws/cc/s_*.jsonl'):
    m = re.match(r'.*/s_([0-9.]+)_([0-9.]+)_(\d+)\.jsonl', f); key = (m.group(1), m.group(2))
    for l in open(f):
        J = json.loads(l); done[key].add(J['i'])
        if J['status'].startswith('FAIL'): fails[key].append(J['i'])
tasks = []
for key in sorted(done):
    miss = sorted(set(range(1911)) - done[key]); redo = sorted(set(fails[key]) | set(miss))
    print(key, 'done', len(done[key]), 'missing', miss, 'fails', fails[key])
    if redo: tasks.append('DR5_BAND=A $PY Borsuk/agents/dr5/cover_check3.py %s %s Borsuk/agents/dr5/out/agg_%s_%s.npz 0 1911 Borsuk/agents/dr5/aws/cc3/s_%s_%s.jsonl %s' % (key[0], key[1], key[0], key[1], key[0], key[1], ','.join(map(str, redo))))
open((_paths_os.environ.get('RIEMANN_PATH_CC8AA6F575', 'input-cc8aa6f575.txt')), 'w').write('\n'.join(tasks) + '\n'); print(len(tasks), 'tasks')

