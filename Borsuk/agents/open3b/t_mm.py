import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
for f in sys.argv[1:]:
    X = np.load(f); t, col = c3b.max_margin(X, 0.6, 1.0, 12); print(f.split('/')[-1], len(X), 'max-margin t*', round(t, 4))
