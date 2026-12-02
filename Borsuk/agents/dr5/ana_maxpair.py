import numpy as np
d = np.load('Borsuk/agents/dr5/out/rr_sorted.npz'); S, L, r, inR = d['S'], d['L'], d['r'], d['inR']
m = np.argmax(S, 1) != 0
print('RR samples with max pair != (0,1):', m.sum(), 'of', len(S))
for i in np.flatnonzero(m)[:10]: print(np.round(S[i], 3).tolist(), np.round(L[i], 3).tolist(), 'inR', inR[i])
S1 = np.load('Borsuk/agents/dr5/out/sorted_samples.npy')
print('R samples s_01 min', S1[:, 0].min(), ' RR s_01 min', S[:, 0].min())
print('R samples: s_01 vs max others: min margin', (S1[:, 0] - S1[:, 1:].max(1)).min())

