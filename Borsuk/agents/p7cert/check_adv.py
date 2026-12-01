import json, sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/p7cert')
from cellgeo import *
for fn in sys.argv[1:]:
    d = json.load(open(fn)); P = np.array(d['P'])
    M, lam, r, oth = cell_data(P, 0)
    vb = vertex_diam2(M, lam, r, bigball=True); vn = vertex_diam2(M, lam, r)
    fb = full_diam2(M, lam, r, bigball=True); fn_ = full_diam2(M, lam, r)
    print(fn.split('/')[-1], 'adv', round(d['val'], 6), 'vertex(bb)', round(np.sqrt(vb[0]), 6), vb[1], 'vertex(no bb)', round(np.sqrt(vn[0]), 6), 'full(bb)', round(np.sqrt(fb[0]), 6), 'full(no bb)', round(np.sqrt(fn_[0]), 6))
