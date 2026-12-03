import numpy as np, sys, json
sys.path.insert(0, '.')
from lpd import *
P, r = load(sys.argv[1]); G = list_colourings(); L = lens_points(P, r)
names = [f'C{a}' for a in range(5)] + [f'L{a}{b}' for a, b in Vp]
for t, v0 in [(1.0, 0.0), (1.0, -0.1), (1.0, -0.2)]:
    w = np.r_[np.zeros(5), np.full(10, v0)]
    S = np.vstack([P, t * L]); D, X = pair_table(P, r, S, w, nstart=12, iters=25)
    v, k = best_colouring(D, G)
    print('t', t, 'v0', v0, 'best value', round(v, 4), 'phi', G[k].tolist())
    print('  contact diams', np.round([D[c, c] for c in range(5)], 3), ' lens diams', np.round([D[5 + i, 5 + i] for i in range(10)], 3))
    for i in range(10):
        a, b = Vp[i]
        print('   L%d%d -> bulk' % (a, b), {c: round(D[5 + i, c], 3) for c in range(5) if c not in (a, b)},
              ' share-index lens', {names[5 + j]: round(D[5 + i, 5 + j], 3) for j in range(10) if j != i and (min(i, j), max(i, j)) not in PET})
