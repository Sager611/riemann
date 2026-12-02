import sys, time, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicelib import *
t0 = time.time()
S = Slice(np.zeros(10), np.full(10, 0.85))
ok = S.obbt(rounds=4)
print('global feasible', ok, 't', round(time.time() - t0, 1))
print('s lo', np.round(S.lo[:10], 4).tolist()); print('s hi', np.round(S.hi[:10], 4).tolist())
print('r', np.round(S.lo[10], 5), np.round(S.hi[10], 5), 'lam lo', np.round(S.lo[11:16], 4).tolist(), 'lam hi', np.round(S.hi[11:16], 4).tolist(), 'ncuts', len(S.cuts))

