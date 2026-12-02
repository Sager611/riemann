import sys, json, numpy as np
inst = json.load(open(sys.argv[1])); A = np.load(sys.argv[2]); X0, c0 = A[:, :4], A[:, 4].astype(int)
P = np.array(inst['centers']); Qm = P[:, :3].T
perms = [(0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2)]
Xs, cs = [], []
for pi in perms:
    Am = Qm[:, list(pi)] @ np.linalg.pinv(Qm); g = np.eye(4); g[:3, :3] = Am
    sig = [0] + [1 + pi[i] for i in range(4)]
    Xs.append(X0 @ g.T); cs.append(np.array([sig[c] for c in c0]))
np.save(sys.argv[3], np.c_[np.vstack(Xs), np.concatenate(cs)])
print('saved', len(np.vstack(Xs)))
