"""Band C float cover (agent dr5): coverbb2.py on the standard enumeration boxes_w7_Cstd.npy -> aws/cov7Cs/.  Usage: mk_qC.py OUT.txt"""
import sys, os, glob, json, re, collections, numpy as np
D = 'Borsuk/agents/dr5'; L = D + '/aws/cov7Cs/locks'
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
N = len(np.load(D + '/out/boxes_w7_Cstd.npy')); q = []
for sl in SL:
    a, b = sl.split()
    for i0 in range(0, N, 120):
        out = '%s/aws/cov7Cs/s_%s_%s_%d.jsonl' % (D, a, b, i0)
        if os.path.exists(out + '.done'): continue
        q.append('mkdir -p %s; mkdir %s/C%s_%s_%d 2>/dev/null || exit 0; rm -f %s; DR5_BAND=C $PY %s/coverbb2.py %s %s %s/out/boxes_w7_Cstd.npy %d %d %s/out/dirs3.npy %s && touch %s.done'
                 % (L, L, a, b, i0, out, D, a, b, D, i0, min(i0 + 120, N), D, out, out))
open(sys.argv[1], 'w').write('\n'.join(q) + '\n'); print(len(q), 'lines, boxes', N)
