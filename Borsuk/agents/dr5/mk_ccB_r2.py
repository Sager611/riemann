import os as _paths_os
import glob, json, re, collections
done = collections.defaultdict(set)
for f in glob.glob('Borsuk/agents/dr5/aws/ccB/s_*.jsonl'):
    m = re.match(r'.*/s_([0-9.]+)_([0-9.]+)_(\d+)(?:\.r\d+)?\.jsonl', f); key = (m.group(1), m.group(2))
    for l in open(f):
        try: done[key].add(json.loads(l)['i'])
        except Exception: pass
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
tasks = []; tot = 0
for sl in SL:
    a, b = sl.split(); miss = sorted(set(range(2088)) - done[(a, b)]); tot += len(miss)
    for i in range(0, len(miss), 40):
        chunk = miss[i:i + 40]
        tasks.append('DR5_BAND=B $PY Borsuk/agents/dr5/cover_check3.py %s %s Borsuk/agents/dr5/out/aggB_%s_%s.npz 0 2088 Borsuk/agents/dr5/aws/ccB/s_%s_%s_%d.r2.jsonl %s' % (a, b, a, b, a, b, chunk[0], ','.join(map(str, chunk))))
open((_paths_os.environ.get('RIEMANN_PATH_9F81DD65CA', 'input-9f81dd65ca.txt')), 'w').write('\n'.join(tasks) + '\n'); print('missing boxes', tot, 'tasks', len(tasks))

