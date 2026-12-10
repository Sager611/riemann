"""Build the remote queue q1.txt (agent dr5).  Order: band-A slice [0, 0.26] cell 0 facet trees; band-B trees, each followed by its exact
check, interleaved 1:8 with the remaining band-B cover boxes (cover_check3.py); then the remaining band-C float-cover boxes.
Every line is idempotent (guards), so the queue can be killed and rebuilt.  Usage: mk_q1.py ROUND"""
import glob, json, re, collections, os, sys
D = 'Borsuk/agents/dr5'; R = int(sys.argv[1])
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
def valid(f):
    """keep only complete JSON lines (a killed run may leave a truncated last line); rewrite the file if needed"""
    good, bad = [], 0
    for l in open(f):
        try: json.loads(l); good.append(l if l.endswith('\n') else l + '\n')
        except Exception: bad += 1
    if bad: open(f, 'w').write(''.join(good))
    return [json.loads(l) for l in good]
def done_idx(sub):
    dn = collections.defaultdict(set)
    for f in glob.glob('%s/aws/%s/s_*.jsonl' % (D, sub)):
        m = re.match(r'.*/s_([0-9.]+)_([0-9.]+)_(\d+)\.jsonl$', f); assert m, f
        for J in valid(f): dn['%s %s' % (m.group(1), m.group(2))].add(J['i'])
    return dn
def runs(idx, mx):
    out, cur = [], []
    for i in idx:
        if cur and (i != cur[-1] + 1 or len(cur) >= mx): out.append(cur); cur = []
        cur.append(i)
    if cur: out.append(cur)
    return out
q = []
for l in open(D + '/treesF_tasks.txt'):
    l = l.strip()
    if l: pk = l.split(' t ')[1].split()[3]; q.append('test -s %s || %s' % (pk, l))
trees = []
for l in open(D + '/treesB_tasks.txt'):
    l = l.strip()
    if not l: continue
    pk = l.split(' t ')[1].split()[3]; tag = os.path.basename(pk)[5:-4]; a, b = tag.split('_')[:2]; out = '%s/aws/tchkB/%s.out' % (D, tag)
    chk = 'DR5_BAND=B $PY %s/tree_check.py %s %s/out/aggB_%s_%s.npz > %s 2>&1' % (D, pk, D, a, b, out)
    trees.append('mkdir -p %s/aws/tchkB; { test -s %s || %s; }; test -s %s && { [[ -s %s && $(< %s) == *CERTIFICATE\\ OK* ]] || %s; }' % (D, pk, l, pk, out, out, chk))
dn = done_idx('ccB'); cc = []; nmiss = 0
for sl in SL:
    a, b = sl.split(); miss = sorted(set(range(2088)) - dn[sl]); nmiss += len(miss)
    for ch in [miss[i:i + 40] for i in range(0, len(miss), 40)]:
        cc.append('DR5_BAND=B $PY %s/cover_check3.py %s %s %s/out/aggB_%s_%s.npz 0 2088 %s/aws/ccB/s_%s_%s_%d.jsonl %s' % (D, a, b, D, a, b, D, a, b, 100000 * R + ch[0], ','.join(map(str, ch))))
while trees or cc:
    if trees: q.append(trees.pop(0))
    for _ in range(8):
        if cc: q.append(cc.pop(0))
dc = done_idx('cov7C'); nC = 0
for sl in SL:
    a, b = sl.split(); miss = sorted(set(range(2088)) - dc[sl]); nC += len(miss)
    for rn in runs(miss, 120):
        q.append('DR5_BAND=C $PY %s/coverbb2.py %s %s %s/out/boxes_w7_C.npy %d %d %s/out/dirs3.npy %s/aws/cov7C/s_%s_%s_%d.jsonl' % (D, a, b, D, rn[0], rn[-1] + 1, D, D, a, b, 100000 * R + rn[0]))
open('%s/q%d.txt' % (D, R), 'w').write('\n'.join(q) + '\n')
print('queue', len(q), 'lines; ccB boxes missing', nmiss, '; cov7C boxes missing', nC)
