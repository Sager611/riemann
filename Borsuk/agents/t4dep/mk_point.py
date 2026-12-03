import json, glob, sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/t4dep')
from pdcf import *
R = []
for f in glob.glob('Borsuk/agents/t4dep/aws/cs1_s0365*.jsonl'): R += [json.loads(l) for l in open(f)]
R5 = sorted([d for d in R if d['K'] == 5], key=lambda d: d['val'])
best = R5[0]; print('best K=5', best['val'], best['kind'])
th = np.array(best['theta']); col = best['col']
s = np.array([0, 0, 0, 0, 0, 1 - best['q'][5]]); X, r, lam = config_from_s(s); print('r', r, 'q', best['q'])
S = sites_from_geom(th, X); S = normalize(S); S = dyadic(S)
th2 = geom_from_sites(S, X)
cfg = make_cfgs([s]); v, vals, acts = evaluate_multi(S, col, cfg, starts(48, 3)); print('numerical after rounding', v)
np.save('Borsuk/agents/t4dep/out/s0365_sites.npy', np.c_[S, col])
write_t4pd('Borsuk/agents/t4dep/tests/s0365_point.in', [s], S, col)
print(open('Borsuk/agents/t4dep/tests/s0365_point.in').read())
