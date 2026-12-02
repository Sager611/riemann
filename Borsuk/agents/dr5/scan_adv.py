import sys, glob, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import *
rows = []
for f in sorted(glob.glob('Borsuk/agents/p7cert/aws/t5*/*.json')):
    J = json.load(open(f)); z = np.array(J['z']); P = z[:20].reshape(5, 4)
    I = info(P)
    rows.append((f.split('aws/')[1], J.get('rule'), J.get('wreg'), J.get('val'), I))
print(len(rows))
import collections
inDR = [x for x in rows if x[4]['inDR'] and not x[4]['cov']]
print('in DR* (num):', len(inDR))
for name, rule, wreg, val, I in sorted(inDR, key=lambda x: -x[4]['sums'])[:60]:
    print('%-55s %-12s %-14s val=%.4f r=%.5f sum=%.4f smax=%.3f s=%s lam=%s' % (name[:55], rule, str(wreg)[:14], val or -1, I['r'], I['sums'], I['s'].max(), np.round(np.sort(I['s'])[::-1][:4], 3), np.round(np.sort(I['lam']), 3)))
ss = np.array([x[4]['sums'] for x in inDR])
print('sum s quantiles in DR*:', np.round(np.quantile(ss, [0, .1, .25, .5, .75, .9, 1]), 4) if len(ss) else None)
print('fraction > D0P7:', np.mean(ss > D0P7) if len(ss) else None)

