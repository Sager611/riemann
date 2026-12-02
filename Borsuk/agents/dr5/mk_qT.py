"""Queue: the reviewed exact checker tree_check.py on the 75 rebased D'' (v2) trees (agent dr5).  Usage: mk_qT.py OUT.txt"""
import sys, glob, os
D = 'Borsuk/agents/dr5'; DN = 'DR5_DNUM=813717991675'; L = D + '/aws/tchkD2/locks'
q = []
for f in sorted(glob.glob(D + '/aws/trees/tree_*.pkl'), key=lambda f: (os.path.basename(f).startswith('tree_0_0.26'), f)):
    tag = os.path.basename(f)[5:-4]; a, b = tag.split('_')[:2]; pk = '%s/aws/treesD2/tree_%s.pkl' % (D, tag); out = '%s/aws/tchkD2/%s.out' % (D, tag)
    q.append('mkdir -p %s; mkdir %s/%s 2>/dev/null || exit 0; [[ -s %s && $(< %s) == *CERTIFICATE\\ OK* ]] || %s $PY %s/tree_check.py %s %s/out/agg_%s_%s.npz > %s 2>&1'
             % (L, L, tag, out, out, DN, D, pk, D, a, b, out))
open(sys.argv[1], 'w').write('\n'.join(q) + '\n'); print(len(q), 'lines')
