"""fitcpd.py (agent t4dep): fit a coloured power diagram with M sites per colour (score_k = max over its sites, softmax over
colours, cross-entropy, Adam) to a sampled colouring; save theta (5M x 6, last column = colour). NUMERICAL helper.
Usage: fitcpd.py COL.npy M OUT.npy [iters] [seed]"""
import sys, numpy as np
A = np.load(sys.argv[1]); Z, zc = A[:, :4], A[:, 4].astype(int); M = int(sys.argv[2]); OUT = sys.argv[3]
IT = int(sys.argv[4]) if len(sys.argv) > 4 else 6000; rng = np.random.default_rng(int(sys.argv[5]) if len(sys.argv) > 5 else 0)
N = len(Z); Xf = np.c_[Z, np.ones(N)]; K = 5 * M; col = np.repeat(np.arange(5), M)
# init: per colour, sites from k-means-ish random samples of that colour (site = point direction with offset)
W = np.zeros((K, 5))
for k in range(5):
    S = Z[zc == k]; idx = rng.choice(len(S), M, replace=False)
    for m in range(M): W[k * M + m, :4] = 3 * S[idx[m]]; W[k * M + m, 4] = -1.5 * S[idx[m]] @ S[idx[m]]
mA = np.zeros_like(W); vA = np.zeros_like(W); lr = 0.03; b1, b2 = 0.9, 0.999; T = 0.05
Y = np.eye(5)[zc]
for it in range(1, IT + 1):
    L = Xf @ W.T                                   # N x K
    Lr = L.reshape(N, 5, M); mx = Lr.max(2, keepdims=True); E = np.exp((Lr - mx) / T); sc = mx[:, :, 0] + T * np.log(E.sum(2))   # soft max per colour
    P_in = E / E.sum(2, keepdims=True)              # N x 5 x M (weights of sites within colour)
    s2 = sc - sc.max(1, keepdims=True); Pr = np.exp(s2); Pr /= Pr.sum(1, keepdims=True)
    G_sc = (Pr - Y) / N                              # dLoss/dscore
    G_L = (G_sc[:, :, None] * P_in).reshape(N, K)
    G = G_L.T @ Xf + 1e-5 * W
    mA = b1 * mA + (1 - b1) * G; vA = b2 * vA + (1 - b2) * G * G
    W -= lr * (mA / (1 - b1 ** it)) / (np.sqrt(vA / (1 - b2 ** it)) + 1e-8)
    if it % 1000 == 0:
        pred = col[np.argmax(Xf @ W.T, 1)]; print(it, 'acc', round(float(np.mean(pred == zc)), 4), flush=True)
np.save(OUT, np.c_[W, col])
