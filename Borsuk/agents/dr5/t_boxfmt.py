import sys, pickle, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
for b in ('B', 'C'):
    X = np.load('Borsuk/agents/dr5/out/boxes_w7_%s.npy' % b); P = pickle.load(open('Borsuk/agents/dr5/out/boxes_exact_128_%s.pkl' % b, 'rb'))
    print(b, X.shape, X.dtype, X[0].tolist() if X.ndim > 1 else X[:3], len(P), [str(v) for v in P[0][0]], [str(v) for v in P[0][1]])
    print('  max hi float', X.max(), ' max exact hi', max(max(h) for l, h in P))
