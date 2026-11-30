import sys, itertools, numpy as np
lat, s_, ys = sys.argv[1], int(sys.argv[2]), sys.argv[3]; y = np.array([int(x) for x in ys.split(',')])
dim = 4 if lat in ('A4', 'A4s') else (8 if lat == 'E8' else int(lat[1:])); R = int(np.floor(np.sqrt(s_))) + 1
ax = np.arange(-R, R + 1, dtype=np.int16); W = np.zeros((1, 0), np.int16)
for d_ in range(dim):
    W = np.hstack([np.repeat(W, len(ax), 0), np.tile(ax, len(W))[:, None]])
    if d_ >= 1: W = W[(W.astype(np.int32) ** 2).sum(1) <= s_]
if lat in ('A4', 'A4s'): W = np.hstack([W, -W.sum(1, keepdims=True)])
Wi = W.astype(np.int64)
ok = ((Wi * Wi).sum(1) <= s_) & (((Wi - y) ** 2).sum(1) <= s_)
if lat[0] == 'D': ok &= Wi.sum(1) % 2 == 0
if lat == 'E8': ok &= (np.all(Wi % 2 == 0, axis=1) | np.all(Wi % 2 == 1, axis=1)) & (Wi.sum(1) % 4 == 0)
V = Wi[ok]; i0 = int(np.flatnonzero((V == 0).all(1))[0]); iy = int(np.flatnonzero((V == y).all(1))[0])
np.save(sys.argv[4], V); print(len(V), i0, iy)
