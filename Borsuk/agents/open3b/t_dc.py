import sys, glob; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
for f in sorted(glob.glob('Borsuk/agents/cex4/aws/dc_*_Y.npy')) + ['Borsuk/agents/cex4/out/ct_ball_final.npy']:
    try:
        X = np.load(f)
    except Exception as e:
        print(f, 'ERR', e); continue
    ok = c3b.admissible(X, 1e-7)
    nE = len(c3b.edges(X, 1e-7))
    t, col = c3b.max_margin(X, 0.7, 1.0, 9)
    dl = c3b.delta(X); A = c3b.Acoords(X)
    print(f.split('/')[-1], X.shape, 'adm', ok, 'unit edges', nE, 't*~', round(t, 4), 'sph', int(np.sum(np.abs(dl) < 1e-6)), 'contactnbrs', int(np.sum(np.min(np.abs(A), 1) < 1e-6)) - 3, flush=True)

