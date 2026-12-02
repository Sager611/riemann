import sys, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
KI = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return KI[(min(i, j), max(i, j))]
R = np.load('Borsuk/agents/dr5/out/mcB1.npz')['R']; S = R[:, 1:11]; L = R[:, 11:16]; SS = np.zeros_like(S)
for i in range(len(S)):
    o = np.argsort(L[i]); inv = {o[q]: q for q in range(5)}
    for k, (a, b) in enumerate(PR): SS[i, kk(inv[a], inv[b])] = S[i, k]
np.save('Borsuk/agents/dr5/out/B_sorted.npy', SS); print(SS.shape)

