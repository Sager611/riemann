"""Consistency of tree pickles with qbuild (rows, bounds), and of the 5 cells of a slice (rule, T irrelevant) (agent dr5).
Usage: pickle_consistency.py BAND TREEDIR AGGPREFIX"""
import sys, os, glob, pickle, numpy as np
os.environ['DR5_BAND'] = sys.argv[1]
sys.path.insert(0, 'Borsuk/agents/dr5')
import qbuild
TD, PRE = sys.argv[2], sys.argv[3]; bad = 0; n = 0
for f in sorted(glob.glob(TD + '/tree_*.pkl')):
    tag = os.path.basename(f)[5:-4]; parts = tag.split('_'); a, b = parts[0], parts[1]
    d = pickle.load(open(f, 'rb')); G = np.load('Borsuk/agents/dr5/out/%s_%s_%s.npz' % (PRE, a, b)); QD = qbuild.build(a, b, G)
    ok = np.array_equal(QD['A'], d['Q']['A']) and np.array_equal(QD['b'], d['Q']['b']) and [tuple(map(float, t)) for t in QD['bounds']] == [tuple(map(float, t)) for t in d['Q']['bounds']]
    ok = ok and tuple(map(float, d['slice'])) == (float(a), float(b))
    n += 1
    if not ok: bad += 1; print('MISMATCH', f)
print('checked', n, 'pickles,', bad, 'mismatches')

