import numpy as np, json
A = np.load('Borsuk/agents/crux3/out/b5_short036_col_0.97.npy'); print(A.shape, A[:3])
inst = json.load(open('Borsuk/agents/crux3/out/inst4_short_0.36.json')); print({k: (v if k != 'centers' else np.round(v, 4).tolist()) for k, v in inst.items() if k in ('centers', 'r')})
P = np.array(inst['centers'])
Z = A[:, :4]; c = A[:, 4].astype(int)
for k in range(5):
    S = Z[c == k]
    if len(S) == 0: continue
    # nearest contact share, z range, mean
    d = np.linalg.norm(S[:, None, :] - P[None], axis=2)
    near = np.bincount(np.argmin(-S[:, :3] @ P[:, :3].T, axis=1), minlength=4)
    print(k, len(S), 'z range', S[:, 3].min().round(3), S[:, 3].max().round(3), 'mean', S.mean(0).round(3), 'argmax <x,q_i> counts', near)
