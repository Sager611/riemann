"""Aggregate exact tree checks: every (slice, cell) has 'CERTIFICATE OK', and the 5 trees of a slice share the rule and Q rows (agent dr5).
Usage: tchk_agg.py TREEDIR TCHKDIR"""
import sys, glob, os, re, pickle, numpy as np
TD, CD = sys.argv[1], sys.argv[2]
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
allok = True; tot_leaves = 0; worst = -1.0
for sl in SL:
    a, b = sl.split(); rules = []; qs = []; row = []
    for c in range(5):
        tag = '%s_%s_c%d' % (a, b, c); pk = '%s/tree_%s.pkl' % (TD, tag); out = '%s/%s.out' % (CD, tag)
        okline = ''
        if os.path.exists(out):
            okline = next((l for l in open(out) if l.startswith('CERTIFICATE OK')), '')
        if not okline: row.append('c%d:missing' % c); allok = False; continue
        m = re.search(r'leaves (\d+) worst bound ([-0-9.e]+)', okline); tot_leaves += int(m.group(1)); worst = max(worst, float(m.group(2)))
        d = pickle.load(open(pk, 'rb')); rules.append((tuple(np.ravel(d['W0'])), tuple(np.ravel(d['Wm'])))); qs.append((d['Q']['A'].tobytes(), d['Q']['b'].tobytes()))
        row.append('c%d:%s' % (c, m.group(1)))
    same = len(set(rules)) <= 1 and len(set(qs)) <= 1
    if not same: allok = False
    print('slice %s-%s: %s  rule&Q identical: %s' % (a, b, ' '.join(row), same))
print('total leaves', tot_leaves, 'worst exact bound', worst)
print('ALL 75 TREES CERTIFIED' if allok else 'INCOMPLETE')

