import json, sys
import numpy as np
sys.path.insert(0, '.')
from sdp_bound import sdp_max_t
R = [json.loads(l) for l in open('enum/real_m5_k5.jsonl')]
for rec in R:
    if rec['best_t'] is None: continue
    lam = np.array(rec['lam']); r = rec['r']
    st, t, G, rho = sdp_max_t(rec, 0.99, lam, np.zeros(5), r, r)
    ev = np.linalg.eigvalsh(G) if G is not None else None
    rank = None if ev is None else int((ev > 1e-6 * ev.max()).sum())
    print(rec['idx'], rec['k'], 'num t %.5f' % rec['best_t'], 'sdp t', None if t is None else '%.5f' % t, st, 'rank', rank)

