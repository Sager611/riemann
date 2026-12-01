import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/p7cert')
from cellgeo import *
from scipy.optimize import brentq
# extremal family
def famD(s, cell=0, bb=False):
    P, lam, r = pos_from_edges2(family_edges(s))
    M, l4, rr, oth = cell_data(P, cell)
    return np.sqrt(vertex_diam2(M, l4, rr, bb)[0]), r, lam
for s in [1.0, 0.95, 0.9, 0.86785, 0.8, 0.75, 0.7, 0.68825, 0.65, 0.62]:
    out = [famD(s, c)[0] for c in range(5)]
    D, r, lam = famD(s, 0)
    d = 1 - s * s
    print('s %.5f r %.6f (2+d)/(5+3d) %.6f lam %s cellD %s' % (s, r, (2 + d) / (5 + 3 * d), np.round(lam, 4), np.round(out, 5)))
f = lambda s: famD(s, 0)[0] - 1
sstar = brentq(f, 0.5, 0.75, xtol=1e-14)
print('threshold s* %.12f r* %.12f' % (sstar, famD(sstar)[1]))
