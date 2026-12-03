r"""rw2_test.py - Rule W2 (PATCH.md §9): Voronoi colours; points with |b| >= 0.28 in two disjoint half-open quarters Q = [a, a+90),
Q' = [a', a'+90) get 3 and 4.  Valid iff every bad pair (same part, distance >= T) has an endpoint in Q ∪ Q'.  Counts valid
(a, a') on a STEP grid; also Rule W (a' = a + 90).  Usage: rw2_test.py T STEP files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, STEP = float(sys.argv[1]), float(sys.argv[2])
for f in sys.argv[3:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: ci = xlib.contacts_row(X)
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    E = np.asarray(xlib.far_edges(X, T)); bad = E[vor[E[:, 0]] == vor[E[:, 1]]] if len(E) else np.zeros((0, 2), int)
    lowb = int((bn[bad.ravel()] < 0.28).sum()) if len(bad) else 0
    A = np.arange(0, 360, STEP)
    if len(bad):
        inq = lambda a, i: ((ba[i] - a) % 360) < 90
        H = np.array([[inq(a, i) for a in A] for i in bad.ravel()]).reshape(len(bad), 2, len(A)).any(1)   # pair has endpoint in Q(a)
    else: H = np.ones((0, len(A)), bool)
    good = 0; tot = 0; goodW = 0
    for ia, a in enumerate(A):
        for ib, a2 in enumerate(A):
            d = (a2 - a) % 360
            if d < 90 or d > 270: continue
            tot += 1; ok = bool((H[:, ia] | H[:, ib]).all())
            good += ok
            if abs(d - 90) < 1e-9: goodW += ok
    print(f'{f.split("/")[-1]:36s} bad pairs {len(bad)} (endpoints with |b| < 0.28: {lowb}); Rule W2 valid {good}/{tot}; Rule W valid {goodW}/{len(A)}', flush=True)
