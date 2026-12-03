r"""s3_test.py - Rule S3 (PATCH.md §9): Voronoi colours; points with |b| > BP and b-angle in [g+120, g+240) get 3, in [g+240, g+360)
get 4, in [g, g+120) keep their Voronoi colour.  Counts valid g on a STEP grid (a colouring of G_T is checked edge by edge).
Usage: s3_test.py T BP STEP files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BP, STEP = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
for f in sys.argv[4:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: ci = xlib.contacts_row(X)
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    E = np.asarray(xlib.far_edges(X, T)); pat = bn > BP; pat[ci] = False
    good = 0; tot = 0; why = {'same-part kept': 0, 'colour 3/4': 0}
    for g in np.arange(0, 360, STEP):
        sec = (((ba - g) % 360) // 120).astype(int)
        col = vor.copy(); col[pat & (sec == 1)] = 3; col[pat & (sec == 2)] = 4
        cf = col[E[:, 0]] == col[E[:, 1]]
        tot += 1
        if cf.any():
            e = E[cf][0]; why['colour 3/4' if col[e[0]] >= 3 else 'same-part kept'] += 1
        else: good += 1
    print(f'{f.split("/")[-1]:36s} T {T} BP {BP}: Rule S3 valid {good}/{tot}; failures {why}', flush=True)
