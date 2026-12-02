"""OBBT of one s_01-slice of the R' relaxation (agent dr5; float, numerical).  Usage: slice_obbt.py T0 T1 OUT.npz [GLOBAL.npz]"""
import sys, time, pickle, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicelib import *
T0, T1, OUT = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
sl = np.zeros(10); sh = np.full(10, 0.85); sl[0] = T0; sh[0] = T1
S = Slice(sl, sh)
if len(sys.argv) > 4:
    G = pickle.load(open(sys.argv[4], 'rb')); S.cuts = list(G['cuts'])
    S.lo[1:16] = np.maximum(S.lo[1:16], G['lo'][1:16]); S.hi[1:16] = np.minimum(S.hi[1:16], G['hi'][1:16])
t0 = time.time(); ok = S.obbt(rounds=4)
pickle.dump({'lo': S.lo, 'hi': S.hi, 'cuts': S.cuts, 'ok': ok, 'slice': (T0, T1)}, open(OUT, 'wb'))
print('slice', T0, T1, 'feasible', ok, 't', round(time.time() - t0, 1), 'ncuts', len(S.cuts))
if ok:
    print(' s lo', np.round(S.lo[:10], 3).tolist()); print(' s hi', np.round(S.hi[:10], 3).tolist())
    print(' r', round(S.lo[10], 5), round(S.hi[10], 5), 'lam lo', np.round(S.lo[11:16], 3).tolist(), 'lam hi', np.round(S.hi[11:16], 3).tolist())

