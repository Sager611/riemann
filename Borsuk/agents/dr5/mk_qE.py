"""Queue of certificate exports (agent dr5), v2 with per-task locks (mkdir) so that several pools can share it.
Per tree: rebase (D'', v2) -> export_tree (DR5TREE 2) -> ref_check; per slice: cover chunks (export_cover); plus cover_check3 re-checks of
the ccD failures.  Usage: mk_qE.py OUT.txt [CHUNK]"""
import sys, glob, os, json, re, collections
D = 'Borsuk/agents/dr5'; DN = 'DR5_DNUM=813717991675'; CH = int(sys.argv[2]) if len(sys.argv) > 2 else 400; L = D + '/aws/cert/locks'
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
JI = {tuple(s.split()): j for j, s in enumerate(SL)}
def lock(name, body): return 'mkdir -p %s; mkdir %s/%s 2>/dev/null || exit 0; %s' % (L, L, name, body)
cov = []
for j, sl in enumerate(SL):
    a, b = sl.split()
    for i0 in range(0, 1911, CH):
        i1 = min(i0 + CH, 1911); part = '%s/aws/cert/DR5COVER_%d.part%04d.txt' % (D, j, i0)
        if os.path.exists(part + '.done'): continue
        cov.append(lock('C%d_%d' % (j, i0), '%s $PY %s/export_cover.py %s %s %s/out/agg_%s_%s.npz %d %s 40 %d %d > %s.log 2>&1 && mv %s.log %s.done'
                        % (DN, D, a, b, D, a, b, j, part, i0, i1, part, part, part)))
trees = []
for f in sorted(glob.glob(D + '/aws/trees/tree_*.pkl'), key=lambda f: (not os.path.basename(f).startswith('tree_0_0.26'), f)):
    tag = os.path.basename(f)[5:-4]; a, b, c = tag.split('_'); j = JI[(a, b)]; ci = int(c[1:])
    pk = '%s/aws/treesD2/tree_%s.pkl' % (D, tag); base = '%s/aws/cert/DR5TREE_%d_c%d' % (D, j, ci)
    if os.path.exists(base + '.ok'): continue
    trees.append(lock('T%d_%d' % (j, ci), 'mkdir -p %s/aws/treesD2; { test -s %s || %s $PY %s/tree_rebase.py %s %s/out/agg_%s_%s.npz %s > %s/aws/treesD2/tree_%s.log 2>&1; }; '
                 '%s $PY %s/export_tree.py %s %s/out/agg_%s_%s.npz %d %s.txt 40 > %s.log 2>&1 && $PY %s/ref_check.py %s/DR5Q.txt %s.txt > %s.chk 2>&1 && mv %s.chk %s.ok'
                 % (D, pk, DN, D, f, D, a, b, pk, D, tag, DN, D, pk, D, a, b, j, base, base, D, D, base, base, base, base)))
# ccD failures -> cover_check3.py (reviewed checker track)
fails = collections.defaultdict(set)
for f in glob.glob(D + '/aws/ccD/s_*.jsonl'):
    m = re.match(r'.*/s_([0-9.]+)_([0-9.]+)_(\d+)\.jsonl$', f)
    for l in open(f):
        try: J = json.loads(l)
        except Exception: continue
        if str(J.get('status', '')).startswith('FAIL'): fails[(m.group(1), m.group(2))].add(J['i'])
rc = []
for (a, b), idx in sorted(fails.items()):
    out = '%s/aws/ccD3/s_%s_%s_9%05d.jsonl' % (D, a, b, min(idx))
    rc.append(lock('R%s_%s' % (a, b), 'mkdir -p %s/aws/ccD3; %s $PY %s/cover_check3.py %s %s %s/out/agg_%s_%s.npz 0 1911 %s %s' % (D, DN, D, a, b, D, a, b, out, ','.join(map(str, sorted(idx))))))
q = rc[:]
while trees or cov:
    if trees: q.append(trees.pop(0))
    if cov: q.append(cov.pop(0))
open(sys.argv[1], 'w').write('\n'.join(q) + '\n'); print(len(q), 'lines;', len(rc), 'ccD re-checks', dict((k, sorted(v)) for k, v in fails.items()))
