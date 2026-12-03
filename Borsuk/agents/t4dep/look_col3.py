import numpy as np, json
A = np.load('Borsuk/agents/crux3/out/b5_short036_col_0.97.npy')
inst = json.load(open('Borsuk/agents/crux3/out/inst4_short_0.36.json')); P = np.array(inst['centers'])
Z = A[:, :4]; c = A[:, 4].astype(int); lab = np.argmax(Z[:, :3] @ P[:, :3].T, axis=1)
np.set_printoptions(linewidth=200)
for k in [0, 2, 3, 4]:
    for v in range(4):
        S = Z[(c == k) & (lab == v)]
        if len(S) < 5: continue
        print('class', k, 'in voronoi', v, 'n', len(S), 'z', S[:, 3].min().round(2), S[:, 3].max().round(2), 'y-mean', S[:, :3].mean(0).round(2),
              'frac z>0.3', np.mean(S[:, 3] > 0.3).round(2))
# top region: who owns points with z > 0.4, by voronoi label
T = (Z[:, 3] > 0.4)
for v in range(4): print('top z>0.4 voronoi', v, np.bincount(c[T & (lab == v)], minlength=5))
# class diameters among samples
for k in range(5):
    S = Z[c == k]; D = np.sqrt(((S[:, None] - S[None]) ** 2).sum(2)); i, j = np.unravel_index(np.argmax(D), D.shape)
    print('class', k, 'sample diam', D.max().round(4), S[i].round(3), S[j].round(3))
