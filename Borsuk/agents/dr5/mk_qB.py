"""Queue for band B (agent dr5): trees on aggB2 with D'' (fast generator) -> export_tree -> ref_check (DR5Q_B.txt), and the exact cover
with the standard box enumeration (export_cover.py) -> parts.  Lines are idempotent and locked.  Usage: mk_qB.py OUT.txt [CHUNK]"""
import sys, os, json
D = 'Borsuk/agents/dr5'; ENV = 'DR5_BAND=B DR5_DNUM=813717991675'; CH = int(sys.argv[2]) if len(sys.argv) > 2 else 300; L = D + '/aws/certB/locks'
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
rules = json.load(open(D + '/rules_B.json'))
def lock(name, body): return 'mkdir -p %s; mkdir %s/%s 2>/dev/null || exit 0; %s' % (L, L, name, body)
trees, cov = [], []
for j, sl in enumerate(SL):
    a, b = sl.split(); rule = ','.join(repr(v) for v in rules[sl]); agg = '%s/out/aggB2_%s_%s.npz' % (D, a, b)
    for c in range(5):
        pk = '%s/aws/treesB2/tree_%s_%s_c%d.pkl' % (D, a, b, c); base = '%s/aws/certB/DR5TREE_%d_c%d' % (D, j, c)
        if os.path.exists(base + '.ok'): continue
        trees.append(lock('T%d_%d' % (j, c), 'mkdir -p %s/aws/treesB2 %s/aws/certB; { test -s %s || %s $PY %s/slice_run.py %s %s %s %s t %d 30000 1 %s > %s/aws/treesB2/tree_%s_%s_c%d.log 2>&1; }; '
                      'test -s %s && %s $PY %s/export_tree.py %s %s %d %s.txt 40 > %s.log 2>&1 && $PY %s/ref_check.py %s/DR5Q_B.txt %s.txt > %s.chk 2>&1 && mv %s.chk %s.ok'
                      % (D, D, pk, ENV, D, a, b, agg, rule, c, pk, D, a, b, c, pk, ENV, D, pk, agg, j, base, base, D, D, base, base, base, base)))
    for i0 in range(0, 2088, CH):
        i1 = min(i0 + CH, 2088); part = '%s/aws/certB/DR5COVER_%d.part%04d.txt' % (D, j, i0)
        if os.path.exists(part + '.done'): continue
        cov.append(lock('C%d_%d' % (j, i0), 'mkdir -p %s/aws/certB; %s DR5_BOXPKL=%s/out/boxes_exact_128_Bstd.pkl $PY %s/export_cover.py %s %s %s %d %s 40 %d %d > %s.log 2>&1 && mv %s.log %s.done'
                        % (D, ENV, D, D, a, b, agg, j, part, i0, i1, part, part, part)))
q = []
while trees or cov:
    if trees: q.append(trees.pop(0))
    if cov: q.append(cov.pop(0))
open(sys.argv[1], 'w').write('\n'.join(q) + '\n'); print(len(q), 'lines')
