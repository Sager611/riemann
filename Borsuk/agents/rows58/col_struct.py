#!/usr/bin/env python3
"""rows58: describe a band colouring (S.npy + col.npy) at the endpoint in the W + Pi frame.
Per class: size, W-sector histogram (nearest contact direction), |w| / |b| ranges, mean Pi-direction of points with |b| > 0.25,
class diameter over admissible pairs (<= 1) and over all pairs."""
import sys, json, numpy as np
S = np.load(sys.argv[1]); col = np.load(sys.argv[2]); K = int(col.max()) + 1
N, D = S.shape; P = S[:3]
w = S[:, :2]; b = S[:, 2:]; nb = np.linalg.norm(b, axis=1); nw = np.linalg.norm(w, axis=1)
sec = np.argmax(w @ P[:, :2].T, axis=1)
n2 = (S * S).sum(1); Dm = np.sqrt(np.maximum(n2[:, None] + n2[None] - 2 * S @ S.T, 0))
print(json.dumps({'N': N, 'K': K, 'contacts_colours': col[:3].tolist()}))
for k in range(K):
    idx = np.flatnonzero(col == k)
    sub = Dm[np.ix_(idx, idx)]
    adm = np.where(sub <= 1 - 1e-9, sub, 0).max()
    hist = np.bincount(sec[idx], minlength=3).tolist()
    big = idx[nb[idx] > 0.25]
    md = (b[big] / nb[big, None]).mean(0) if len(big) else np.zeros(D - 2)
    # spread of Pi-directions of big points: max angle to mean direction
    if len(big):
        u = b[big] / nb[big, None]; mdn = md / max(np.linalg.norm(md), 1e-12)
        ang = np.degrees(np.arccos(np.clip(u @ mdn, -1, 1))); amax = float(ang.max()); amed = float(np.median(ang))
    else: amax = amed = None
    print(json.dumps({'class': k, 'size': len(idx), 'sector_hist': hist, 'w_range': [round(float(nw[idx].min()), 3), round(float(nw[idx].max()), 3)],
                      'b_range': [round(float(nb[idx].min()), 3), round(float(nb[idx].max()), 3)], 'n_big_b': len(big),
                      'mean_dir_norm': round(float(np.linalg.norm(md)), 3), 'big_angle_to_mean(max,median)': [None if amax is None else round(amax, 1), None if amed is None else round(amed, 1)],
                      'diam_adm(<1)': round(float(adm), 4), 'diam_all': round(float(sub.max()), 4)}))
