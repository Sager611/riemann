import json, numpy as np, sys
sys.path.insert(0, 'Borsuk/agents/open5')
from geom5 import simplex_dirs
r = 5/16
P = np.sqrt(r) * simplex_dirs()
json.dump({'P': P.tolist(), 'r': r}, open('Borsuk/agents/open5/kkm/reg_5_16.json', 'w'))
print('ok', (P**2).sum(1))
