import sys, pickle, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicelib import *
S = Slice(np.zeros(10), np.full(10, 0.85)); ok = S.obbt(rounds=4)
pickle.dump({'lo': S.lo, 'hi': S.hi, 'cuts': S.cuts, 'ok': ok}, open('Borsuk/agents/dr5/out/global_relax.pkl', 'wb'))
print('saved', ok, len(S.cuts))

