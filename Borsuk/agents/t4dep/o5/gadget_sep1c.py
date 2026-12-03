"""gadget_sep1c.py (agent t4dep): float check that SEP-1c (delta = 1/2) colours each certified plain-SEP-1 gadget set (gadgets/*.json)."""
import sys, os, json, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
os.environ['SC_MERGE'] = '0.5'
from sep import analyse
from fractions import Fraction as Fr
for f in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gadgets', '*.json'))):
    J = json.load(open(f)); C = [[float(Fr(c)) for c in p] for p in J['contacts']]; G = [[float(Fr(c)) for c in p] for p in J['points']]
    X = np.array(C + G)
    if X.shape[1] == 5: X = X @ blockers.BH
    T = float(Fr(J['T'])); rec = analyse(os.path.basename(f), X, T)
    print('%-24s T %-8s n %2d  plain SEP-1 certified fail; SEP-1c colours it: %s' % (os.path.basename(f), J['T'], len(X), rec['SEP1_ok']))
