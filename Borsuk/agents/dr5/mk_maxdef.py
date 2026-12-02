import sys, pickle, time, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicelib import *
t0 = time.time()
S = Slice(np.zeros(10), np.full(10, 0.85), label='maxdef'); ok = S.obbt(rounds=5)
pickle.dump({'lo': S.lo, 'hi': S.hi, 'cuts': S.cuts, 'ok': ok, 'label': 'maxdef'}, open('Borsuk/agents/dr5/out/global_maxdef.pkl', 'wb'))
print('maxdef global', ok, 'ncuts', len(S.cuts), 't', round(time.time() - t0, 1))
print(' s lo', np.round(S.lo[:10], 3).tolist()); print(' s hi', np.round(S.hi[:10], 3).tolist())
print(' r', round(S.lo[10], 5), round(S.hi[10], 5), 'lam lo', np.round(S.lo[11:16], 3).tolist(), 'lam hi', np.round(S.hi[11:16], 3).tolist())

