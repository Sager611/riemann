"""mk_qB5.py — band-B queue (agent open5), re-running dr5's band-B pipeline (dr5 code and inputs read-only from Borsuk/agents/dr5)
with outputs under Borsuk/agents/open5/aws/bandB.  Lines are idempotent (skip when .ok/.done exists) and locked.
Cell 0 (lightest contact) trees run as 4 facet runs (DR5_FACETS = 0 / 2 / 4 / 6) merged by dr5's merge_facets.py.
Usage: python mk_qB5.py OUT.txt [CHUNK]"""
import sys, json
DR = 'Borsuk/agents/dr5'; DO = 'Borsuk/agents/open5/aws/bandB'; ENV = 'DR5_BAND=B DR5_DNUM=813717991675'
CH = int(sys.argv[2]) if len(sys.argv) > 2 else 300; LK = DO + '/locks'
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62',
      '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
rules = json.load(open('Borsuk/agents/dr5/rules_B.json'))
pre = 'mkdir -p %s/treesB2 %s/certB %s; ' % (DO, DO, LK)
def locked(name, skipfile, body):
    return pre + 'test -e %s && exit 0; mkdir %s/%s 2>/dev/null || exit 0; %s' % (skipfile, LK, name, body)
facet_lines, tree_lines, cov_lines = [], [], []
for j, sl in enumerate(SL):
    a, b = sl.split(); rule = ','.join(repr(v) for v in rules[sl]); agg = '%s/out/aggB2_%s_%s.npz' % (DR, a, b)
    for c in range(5):
        pk = '%s/treesB2/tree_%s_%s_c%d.pkl' % (DO, a, b, c); base = '%s/certB/DR5TREE_%d_c%d' % (DO, j, c)
        export = ('test -s %s && %s $PY %s/export_tree.py %s %s %d %s.txt 40 > %s.log 2>&1 && $PY %s/ref_check.py %s/DR5Q_B.txt %s.txt > %s.chk 2>&1 '
                  '&& mv %s.chk %s.ok' % (pk, ENV, DR, pk, agg, j, base, base, DR, DR, base, base, base, base))
        if c == 0:
            fpk = []
            for f in (0, 2, 4, 6):
                fp = '%s/treesB2/tree_%s_%s_c0_f%d.pkl' % (DO, a, b, f); fpk.append(fp)
                facet_lines.append(locked('F%d_%d' % (j, f), fp, '%s DR5_FACETS=%d $PY %s/slice_run.py %s %s %s %s t 0 30000 1 %s > %s.log 2>&1'
                                          % (ENV, f, DR, a, b, agg, rule, fp, fp)))
            merge = ' && '.join('test -s %s' % fp for fp in fpk)
            tree_lines.append(locked('T%d_0' % j, base + '.ok', '{ test -s %s || { %s && $PY %s/merge_facets.py %s %s > %s.merge.log 2>&1; }; }; %s'
                                     % (pk, merge, DR, pk, ' '.join(fpk), pk, export)))
        else:
            tree_lines.append(locked('T%d_%d' % (j, c), base + '.ok', '{ test -s %s || %s $PY %s/slice_run.py %s %s %s %s t %d 30000 1 %s > %s/treesB2/tree_%s_%s_c%d.log 2>&1; }; %s'
                                     % (pk, ENV, DR, a, b, agg, rule, c, pk, DO, a, b, c, export)))
    for i0 in range(0, 2088, CH):
        i1 = min(i0 + CH, 2088); part = '%s/certB/DR5COVER_%d.part%04d.txt' % (DO, j, i0)
        cov_lines.append(locked('C%d_%d' % (j, i0), part + '.done', '%s DR5_BOXPKL=%s/out/boxes_exact_128_Bstd.pkl $PY %s/export_cover.py %s %s %s %d %s 40 %d %d > %s.log 2>&1 && mv %s.log %s.done'
                                % (ENV, DR, DR, a, b, agg, j, part, i0, i1, part, part, part)))
q = facet_lines[:]
t, cv = tree_lines[:], cov_lines[:]
while t or cv:
    if t: q.append(t.pop(0))
    if cv: q.append(cv.pop(0))
open(sys.argv[1], 'w').write('\n'.join(q) + '\n'); print(len(q), 'lines:', len(facet_lines), 'facet,', len(tree_lines), 'tree,', len(cov_lines), 'cover')
