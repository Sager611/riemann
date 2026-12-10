"""Build the remote queue q<R>.txt (agent dr5); every line idempotent (guards / missing boxes only).
Sections (in the given order): Atree = band-A trees rebased to D'' + exact checks; Acov = band-A exact cover with D'';
Xfloat = float cover of band X (B, C) on the full box list; Xtree = band-X trees + exact checks; Xcov = band-X exact cover (cover_check3.py).
Usage: mk_q.py R SECTION[,SECTION...]     e.g. mk_q.py 4 Atree,Acov,Bfloat,Cfloat"""
import glob, json, re, collections, os, sys, pickle
import numpy as np
D = 'Borsuk/agents/dr5'; R = int(sys.argv[1]); SECS = sys.argv[2].split(','); DN = 'DR5_DNUM=813717991675'
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
def valid(f):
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
        for J in valid(f):
            if not str(J.get('status', '')).startswith('FAIL'): dn['%s %s' % (m.group(1), m.group(2))].add(J['i'])
    return dn
def runs(idx, mx):
    out, cur = [], []
    for i in idx:
        if cur and (i != cur[-1] + 1 or len(cur) >= mx): out.append(cur); cur = []
        cur.append(i)
    if cur: out.append(cur)
    return out
def chk(pk, out, pre, a, b, env):
    return '[[ -s %s && $(< %s) == *CERTIFICATE\\ OK* ]] || %s $PY %s/tree_check.py %s %s/out/%s_%s_%s.npz > %s 2>&1' % (out, out, env, D, pk, D, pre, a, b, out)
q = []; info = []
for sec in SECS:
    n0 = len(q)
    if sec in ('Atree', 'Atree2'):
        TD, CD = ('treesD', 'tchkD') if sec == 'Atree' else ('treesD2', 'tchkD2')
        tA = sorted(glob.glob(D + '/aws/trees/tree_*.pkl'), key=lambda f: (not os.path.basename(f).startswith('tree_0_0.26'), f))
        for f in tA:
            tag = os.path.basename(f)[5:-4]; a, b = tag.split('_')[:2]; pk = '%s/aws/%s/tree_%s.pkl' % (D, TD, tag); out = '%s/aws/%s/%s.out' % (D, CD, tag)
            if os.path.exists(out) and 'CERTIFICATE OK' in open(out).read(): continue
            q.append('mkdir -p %s/aws/%s %s/aws/%s; { test -s %s || %s $PY %s/tree_rebase.py %s %s/out/agg_%s_%s.npz %s > %s/aws/%s/tree_%s.log 2>&1; }; test -s %s && { %s; }'
                     % (D, TD, D, CD, pk, DN, D, f, D, a, b, pk, D, TD, tag, pk, chk(pk, out, 'agg', a, b, DN)))
    elif sec == 'Acov':
        dn = done_idx('ccD')
        for sl in SL:
            a, b = sl.split()
            for rn in runs(sorted(set(range(1911)) - dn[sl]), 48):
                q.append('mkdir -p %s/aws/ccD; %s $PY %s/cover_check2.py %s %s %s/out/agg_%s_%s.npz %d %d %s/aws/ccD/s_%s_%s_%d.jsonl' % (D, DN, D, a, b, D, a, b, rn[0], rn[-1] + 1, D, a, b, 100000 * R + rn[0]))
    elif sec.endswith('float'):
        X = sec[0]; N = len(np.load('%s/out/boxes_w7_%s.npy' % (D, X))); dc = done_idx('cov7' + X)
        for sl in SL:
            a, b = sl.split()
            for rn in runs(sorted(set(range(N)) - dc[sl]), 120):
                q.append('mkdir -p %s/aws/cov7%s; DR5_BAND=%s $PY %s/coverbb2.py %s %s %s/out/boxes_w7_%s.npy %d %d %s/out/dirs3.npy %s/aws/cov7%s/s_%s_%s_%d.jsonl' % (D, X, X, D, a, b, D, X, rn[0], rn[-1] + 1, D, D, X, a, b, 100000 * R + rn[0]))
    elif sec.endswith('tree'):
        X = sec[0]
        for l in open('%s/trees%s_tasks.txt' % (D, X)):
            l = l.strip()
            if not l: continue
            pk = l.split(' t ')[1].split()[3]; tag = os.path.basename(pk)[5:-4]; a, b = tag.split('_')[:2]; out = '%s/aws/tchk%s/%s.out' % (D, X, tag)
            q.append('mkdir -p %s/aws/tchk%s %s/aws/trees%s; { test -s %s || %s; }; test -s %s && { %s; }' % (D, X, D, X, pk, l, pk, chk(pk, out, 'agg' + X, a, b, 'DR5_BAND=' + X)))
    elif sec.endswith('cov'):
        X = sec[0]; N = len(pickle.load(open('%s/out/boxes_exact_128_%s.pkl' % (D, X), 'rb'))); dn = done_idx('cc' + X)
        for sl in SL:
            a, b = sl.split(); miss = sorted(set(range(N)) - dn[sl])
            for ch in [miss[i:i + 40] for i in range(0, len(miss), 40)]:
                q.append('mkdir -p %s/aws/cc%s; DR5_BAND=%s $PY %s/cover_check3.py %s %s %s/out/agg%s_%s_%s.npz 0 %d %s/aws/cc%s/s_%s_%s_%d.jsonl %s' % (D, X, X, D, a, b, D, X, a, b, N, D, X, a, b, 100000 * R + ch[0], ','.join(map(str, ch))))
    else: raise ValueError(sec)
    info.append('%s %d' % (sec, len(q) - n0))
open('%s/q%d.txt' % (D, R), 'w').write('\n'.join(q) + '\n')
print('queue q%d:' % R, len(q), 'lines;', ', '.join(info))
