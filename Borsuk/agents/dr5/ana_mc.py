import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
R = np.vstack([np.load(f)['R'] for f in sys.argv[1:]])
r = R[:, 0]; S = R[:, 1:11]; L = R[:, 11:16]; ET = R[:, 16:21]
print('n', len(R), 'r range', r.min(), r.max())
print('sum s range', S.sum(1).min(), S.sum(1).max())
ss = -np.sort(-S, 1)
print('sorted s quantiles (rows: q0,q10,q50,q90,q100):')
print(np.round(np.quantile(ss, [0, .1, .5, .9, 1], axis=0), 3))
sl = np.sort(L, 1)
print('sorted lam quantiles:'); print(np.round(np.quantile(sl, [0, .1, .5, .9, 1], axis=0), 3))
# type: top-two pairs adjacency
def adj(k, l): return len(set(PR[k]) & set(PR[l])) > 0
o = np.argsort(-S, 1)
types = {}
for i in range(len(S)):
    k, l, m = o[i, 0], o[i, 1], o[i, 2]
    t = ('A' if ss[i, 0] >= 0.5 else 'B', 'adj' if adj(k, l) else 'dis', round(ss[i,1] / max(ss[i,0],1e-9), 1))
    types[t] = types.get(t, 0) + 1
for t in sorted(types): print(t, types[t])
# is the max pair the two lightest contacts?
lightpair = 0
for i in range(len(S)):
    a, b = PR[o[i, 0]]; two = set(np.argsort(L[i])[:2])
    lightpair += (two == {a, b})
print('max-defect pair = two lightest:', lightpair, '/', len(S))
print('eta min quantiles', np.round(np.quantile(ET.min(1), [0, .5, 1]), 4))

