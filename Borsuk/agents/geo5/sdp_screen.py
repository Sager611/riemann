"""sdp_screen.py (agent geo5): dimension-free SDP slack t at the R^4 census optimum (lam, r) of every system (one solve each), and
at the same lam with r capped at RCAP.  Usage: sdp_screen.py OUT.jsonl RCAP FILES..."""
import sys, json
import numpy as np
sys.path.insert(0, '.')
from sdp_bound import sdp_max_t
out = sys.argv[1]; rcap = float(sys.argv[2]); R = []
for f in sys.argv[3:]:
    for l in open(f): R.append(json.loads(l))
with open(out, 'w') as fo:
    for i, rec in enumerate(R):
        if rec['best_t'] is None: continue
        m = rec.get('m', 5); cl = None if m == 5 else [[0], [1], [2], [3, 4]]
        lam = np.array(rec['lam']); r = rec['r']
        st, t, G, rho = sdp_max_t(rec, 0.99, lam, np.zeros(5), r, r, clusters=cl)
        st2, t2, G2, rho2 = sdp_max_t(rec, 0.99, lam, np.zeros(5), min(r, rcap), min(r, rcap), clusters=cl)
        fo.write(json.dumps({'k': rec['k'], 'm': m, 'F': rec['F'], 'edges': rec['edges'], 't4': rec['best_t'], 'r': r, 'lam': rec['lam'], 'tsdp': t, 'tsdp_cap': t2}) + '\n')
        if i % 100 == 0: print(i, flush=True)

