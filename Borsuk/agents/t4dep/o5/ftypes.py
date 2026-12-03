"""ftypes.py (agent t4dep, Open5 scope): far-contact TYPES of points of admissible five-contact sets.  For x in K, F(x) = {a : |x - p_a| >= T}
(the contacts x is near-diametral to).  Reports: type frequencies, and for near-diametral pairs (x, y) (both non-contacts) the type pairs,
the fraction with F(x) ∩ F(y) nonempty, and |F| statistics.  Usage: ftypes.py T NAME [NAME ...]"""
import sys, os, json, itertools
import numpy as np
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
T = float(sys.argv[1]); names = sys.argv[2:]
for B in blockers.load_all():
    if B['name'] not in names: continue
    X = B['Xf']; n = len(X); D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); far = D >= T - 1e-9; np.fill_diagonal(far, False)
    F = [frozenset(int(a) for a in np.nonzero(far[x, :5])[0]) for x in range(n)]
    tc = Counter(len(F[x]) for x in range(5, n)); types = Counter(tuple(sorted(F[x])) for x in range(5, n) if len(F[x]) >= 2)
    I, J = np.nonzero(np.triu(far, 1)); pairs = [(i, j) for i, j in zip(I, J) if i >= 5 and j >= 5]
    inter = sum(1 for i, j in pairs if F[i] & F[j]); both = Counter((len(F[i]), len(F[j])) if len(F[i]) <= len(F[j]) else (len(F[j]), len(F[i])) for i, j in pairs)
    print(B['name'], 'r %.4f n %d T %.3f' % (B['rf'], n, T), '| |F| counts', dict(sorted(tc.items())), '| types |F|>=2 (top)', types.most_common(6))
    print('    far pairs', len(pairs), '; with a common far contact', inter, '; (|F(x)|,|F(y)|) counts', dict(sorted(both.items())))
