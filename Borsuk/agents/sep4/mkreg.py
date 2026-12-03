"""mkreg.py (agent sep4): regular four-contact configurations on a fine r grid -> conf/regs_<r>.json"""
import json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'conf')
V = np.array([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]], float) / np.sqrt(3)
for r in [0.302, 0.305, 0.308, 0.31, 0.3125, 0.315, 0.3175, 0.32, 0.325, 0.33, 1 / 3, 0.34, 0.345, 0.35, 0.355, 0.36, 0.3649]:
    P = np.hstack([V * np.sqrt(r), np.zeros((4, 1))])
    json.dump({'r': r, 'P': P.tolist(), 'weights': [0.25] * 4, 'note': 'regular'}, open(os.path.join(OUT, 'regs_%.4f.json' % r), 'w'))
