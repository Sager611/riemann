import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
X = c3b.load_q3('Borsuk/agents/open3/cex_points.txt')
print(X.shape, c3b.admissible(X, 1e-9))
E = c3b.edges(X, 1e-9); print('edges', len(E))
col = c3b.sat_colour(len(X), E, 5, fix={0:0,1:1,2:2}); print('5col', col is not None, c3b.check_col(E, col))
col3 = c3b.sat_colour(len(X), E, 3, fix={0:0,1:1,2:2}); print('3col', col3 is not None)
t, cb = c3b.max_margin(X, 0.5, 1.0, 12); print('max margin t*', t)

