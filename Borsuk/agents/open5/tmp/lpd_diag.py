import numpy as np, sys, json
sys.path.insert(0, '.')
from lpd import *
P, r = load(sys.argv[1]); G = list_colourings(); L = lens_points(P, r)
names = [f'C{a}' for a in range(5)] + [f'L{a}{b}' for a, b in Vp]
for t, v0 in [(1.0, -0.3), (1.0, -0.5), (1.0, -0.8), (1.0, -2.0)]:
    w = np.r_[np.zeros(5), np.full(10, v0)]
    v, k, D = value(P, r, L, w, t, G)
    g = G[k]; col = list(range(5)) + list(g)
    items = []
    for i in range(15):
        for j in range(i, 15):
            if col[i] == col[j] and D[i, j] > 0: items.append((D[i, j], names[i], names[j]))
    items.sort(reverse=True)
    print(t, v0, round(v, 4), g.tolist(), [(round(a, 4), b, c) for a, b, c in items[:8]])
    print('  contact diams', np.round([D[c, c] for c in range(5)], 4), 'lens diams', np.round([D[5 + i, 5 + i] for i in range(10)], 3))
