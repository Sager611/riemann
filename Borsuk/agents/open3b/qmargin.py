"""qmargin.py - quarter family with margin (open3b): non-contact points with |b| >= h fixed to their b-quarter colour
(rotation alpha), all other points free (SAT); test colourability of the T-far graph for alpha on a grid."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
def qtest(X, T, h, alphas=np.arange(0, 90, 1.0)):
    D2 = c3b.dist2(X); E = np.argwhere(np.triu(D2 >= T * T - 1e-12, 1))
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); ang = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    ok = []
    for al in alphas:
        q = (((ang - al) % 360) // 90).astype(int)
        fix = {i: int(q[i]) for i in range(3, len(X)) if nb[i] >= h}
        # contacts free; class 4 = extra
        col = c3b.sat_colour(len(X), E, 5, fix=fix)
        ok.append(col is not None)
    return np.array(ok)
for f in sys.argv[1:]:
    X = np.load(f) if f.endswith('.npy') else c3b.load_q3(f)
    for T in [0.9, 0.95, 0.97]:
        for h in [0.05, 0.15, 0.3]:
            ok = qtest(X, T, h)
            print(f'{f.split("/")[-1]} T={T} h={h}: quarter-fixed colourable for {ok.sum()}/{len(ok)} rotations', flush=True)

