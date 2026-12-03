r"""rw_test.py - Rule W on the strict patch extension (PATCH.md §9): near points Voronoi; patch: rotation a, semicircle [a, a+180)
quarters -> 3, 4; the other semicircle gets a canonical contact colour c(x) in L'(x) = allowed contact colours:
 mode v: Voronoi colour of u_x if allowed, else the allowed contact nearest in R^4;  mode n: nearest allowed contact in R^4.
Counts rotations a (grid STEP over [0, 360)) giving a proper colouring of G_T.  Usage: rw_test.py T BP STEP MODE files..."""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BP, STEP, MODE = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
for f in sys.argv[5:]:
    X = xlib.load(f); n = len(X); ci = xlib.contacts(X)
    if ci is None: ci = xlib.contacts_row(X)
    if ci is None or len(ci) < 3: print(f, 'no contacts'); continue
    Pc, Wb, Pb = xlib.frame(X, ci); b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
    xw = X @ Wb @ Wb.T; dW = np.linalg.norm(xw[:, None, :] - Pc[None, :, :], axis=2); vor = np.argmin(dW, 1); vor[ci] = [0, 1, 2]
    nc = np.ones(n, bool); nc[ci] = False; P = nc & (bn >= BP); N = ~P
    E = np.asarray(xlib.far_edges(X, T))
    allowed = {int(i): {0, 1, 2} for i in np.flatnonzero(P)}
    for i, j in E:
        if P[i] and N[j]: allowed[int(i)].discard(int(vor[j]))
        if P[j] and N[i]: allowed[int(j)].discard(int(vor[i]))
    d4 = np.linalg.norm(X[:, None, :] - X[ci][None], axis=2)
    canon = {}
    for i, al in allowed.items():
        if not al: canon[i] = -1; continue
        if MODE == 'v' and vor[i] in al: canon[i] = int(vor[i])
        else: canon[i] = min(al, key=lambda k: d4[i, k])
    PE = E[P[E[:, 0]] & P[E[:, 1]]] if len(E) else np.zeros((0, 2), int)
    good = 0; tot = 0; why = {'empty': 0, 'H': 0, 'Hp': 0}
    pidx = np.flatnonzero(P)
    for a in np.arange(0, 360, STEP):
        rel = (ba - a) % 360; col = np.full(n, -1)
        inH = rel < 180
        col[P & inH & (rel < 90)] = 3; col[P & inH & (rel >= 90)] = 4
        bad = False
        for i in pidx[~inH[pidx]]:
            col[i] = canon[int(i)]
            if col[i] < 0: bad = True
        tot += 1
        if bad: why['empty'] += 1; continue
        cf = col[PE[:, 0]] == col[PE[:, 1]] if len(PE) else np.zeros(0, bool)
        if cf.any():
            e = PE[cf][0]; why['H' if col[e[0]] >= 3 else 'Hp'] += 1; continue
        good += 1
    print(f'{f.split("/")[-1]:36s} T {T} BP {BP} mode {MODE}: patch {int(P.sum())}, Rule W valid {good}/{tot}; failures {why}', flush=True)
