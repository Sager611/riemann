import json, numpy as np, sys
sys.path.insert(0, 'Borsuk/agents/cex4')
from r5lib import family_r, embed, weights
out = []
for rt, note in ((0.3752, 'F2 split apex near 3/8: sampled beta5 in [0.945, 0.95) (2.8k samples)'), (0.37505, 'F2 split apex: sampled beta5 in [0.945, 0.95) (3.9k samples)')):
    P, r, s = family_r(rt)
    out.append(('cex4_F2_%s.json' % rt, {'r': r, 'P': P.tolist(), 'weights': weights(P).tolist(), 'short_edge': s, 'rule': 'contacts-only outer body Omega_5(P)', 'value': note, 'who': 'cex4'}))
P, r = embed([1] * 9 + [0.0005])
out.append(('cex4_limit_tet.json', {'r': r, 'P': P.tolist(), 'weights': weights(P).tolist(), 'short_edge': 0.0005, 'rule': 'contacts-only outer body (limit r -> 3/8: regular unit tetrahedron, split apex merged)', 'value': 'beta5 >= 0.96 (12.8k-sample far graph UNSAT, certifiable); CEGAR with optimised kill points: UNSAT at 0.95 with 563 points, still growing at 0.97 (1,100 points, memory cap), STALL at 0.99 (691 points)', 'who': 'cex4'}))
for fn, J in out:
    json.dump(J, open('Borsuk/agents/crux/pair/' + fn, 'w'), indent=1)
    print(fn, round(J['r'], 6))
