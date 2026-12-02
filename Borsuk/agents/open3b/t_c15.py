import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
exec(open('Borsuk/agents/open3b/crown_exact.py').read().split('def d2(x, y):')[0])
X = np.array([[float(c) for c in x] for x in (P + T + [C[(v, k)] for v in range(3) for k in range(3)])])
np.save('Borsuk/agents/open3b/out/C15star.npy', X)
t, col = c3b.max_margin(X, 0.5, 1.0, 16)
print('beta5(C15*) ~', round(t, 5), 'colouring', col)
print('admissible', c3b.admissible(X, 1e-12))

