"""fitcol.py (agent t4dep): fit a K-site coloured power diagram to a sampled colouring (softmax regression), save theta (K x 6).
Usage: fitcol.py COL.npy INST.json OUT.npy [K_extra_per_class]"""
import sys, json, numpy as np
A = np.load(sys.argv[1]); Z, zc = A[:, :4], A[:, 4].astype(int)
inst = json.load(open(sys.argv[2])); P = np.array(inst['centers'])
Xf = np.c_[Z, np.ones(len(Z))]; Y = np.eye(5)[zc]; W = np.zeros((5, 5)); lr = 2.0
for it in range(20000):
    S = Xf @ W.T; S -= S.max(1, keepdims=True); E = np.exp(S); Pr = E / E.sum(1, keepdims=True)
    G = (Pr - Y).T @ Xf / len(Z) + 1e-5 * W
    W -= lr * G
print('fit acc', np.mean(np.argmax(Xf @ W.T, 1) == zc))
np.save(sys.argv[3], np.c_[W, np.arange(5)])
print(np.round(W, 3))
