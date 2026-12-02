import sys, glob; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
def circ_range(a):
    a = np.sort(a % 360)
    if len(a) < 2: return 0.0, (a[0] if len(a) else 0)
    gaps = np.diff(np.r_[a, a[0] + 360]); k = np.argmax(gaps)
    return 360 - gaps[k], a[(k + 1) % len(a)]
for f in ['Borsuk/agents/cex4/aws/dc_0.97_s6_Y.npy', 'Borsuk/agents/cex4/aws/dc_0.9_s3_Y.npy']:
    X = np.load(f)
    t, col = c3b.max_margin(X, 0.7, 1.0, 10)
    print(f.split('/')[-1], 't*', round(t, 4))
    A = c3b.Acoords(X); b = c3b.bvec(X); nb = np.linalg.norm(b, axis=1); ang = np.degrees(np.arctan2(b[:, 1], b[:, 0]))
    dl = c3b.delta(X)
    D = np.sqrt(c3b.dist2(X))
    for c in range(5):
        I = np.flatnonzero(col == c)
        cont = [k for k in range(3) if col[k] == c]
        big = I[nb[I] > 0.05]
        rg, st = circ_range(ang[big]) if len(big) else (0, 0)
        dmin = D[np.ix_(I, range(3))].min(0) if len(I) else None
        print(f'  class {c}: n={len(I)} contacts={cont} b-angle range {rg:.0f} from {st:.0f} (|b|>.05: {len(big)}) |b| [{nb[I].min():.3f},{nb[I].max():.3f}] dist-to-contacts min {np.round(dmin,3)} max {np.round(D[np.ix_(I, range(3))].max(0),3)} diam {D[np.ix_(I,I)].max():.3f}')

