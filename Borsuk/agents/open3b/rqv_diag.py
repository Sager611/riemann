r"""rqv_diag.py - why Rules A/B fail on a set: best choice (fewest class-5 edges) and the types of the conflicting points.
Usage: rqv_diag.py T beta STEP file"""
import sys, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np
import xlib
T, BETA, STEP, f = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
X = xlib.load(f); n = len(X); ci = xlib.contacts(X); Pc, Wb, Pb = xlib.frame(X, ci)
b = X @ Pb; bn = np.linalg.norm(b, axis=1); ba = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360
far = bn >= BETA; near = ~far
A = np.vstack([Pc.T, np.ones(3)]); mu = np.linalg.lstsq(A, np.vstack([(X @ Wb @ Wb.T).T, np.ones(n)]), rcond=None)[0].T
part = np.argmax(mu, 1); part[ci] = [0, 1, 2]; delta = 1 / 3 - np.sum(X * X, 1)
E = xlib.far_edges(X, T); adj = np.zeros((n, n), bool); adj[E[:, 0], E[:, 1]] = adj[E[:, 1], E[:, 0]] = True
dc = np.sqrt(np.maximum(((X[:, None] - Pc[None]) ** 2).sum(-1), 0)); farc = dc >= T - 1e-12
fap = np.stack([adj[:, near & (part == k)].any(1) & far for k in range(3)], 1)
fapc = np.stack([adj[:, ci[k]] & far for k in range(3)], 1)            # T-far from the contact itself
print(f'n {n}: far {far.sum()}, near {near.sum()}; far points T-far from a near point of part k: {fap.sum(0).tolist()}, from contact k: {fapc.sum(0).tolist()}')
best = (10 ** 9, None)
for phi in np.arange(0, 90, STEP):
    q = (((ba - phi) % 360) // 90).astype(int)
    for rule in 'AB':
        for lab in itertools.permutations(range(3)):
            for cj in itertools.permutations(range(4), 2 if rule == 'A' else 3):
                for variant, F in (('parts', fap), ('contacts', fapc)):
                    c5 = near & (part == lab[2]) if rule == 'A' else np.zeros(n, bool)
                    for t in range(len(cj)): c5 = c5 | (F[:, lab[t]] & (q == cj[t]))
                    idx = np.flatnonzero(c5); ne = int(adj[np.ix_(idx, idx)].sum()) // 2
                    if variant == 'parts' and ne < best[0]: best = (ne, (phi, rule, lab, cj, idx))
                    if variant == 'contacts': pass
print('best (parts variant): class-5 edges', best[0], 'at phi, rule, lab, colours', best[1][:4])
phi, rule, lab, cj, idx = best[1]
I, J = np.nonzero(np.triu(adj[np.ix_(idx, idx)], 1))
def kind(i):
    return f'{"near" if near[i] else "far"} part{part[i]} Tfar{"".join(str(k) for k in range(3) if farc[i, k]) or "-"} |b| {bn[i]:.3f} ang {ba[i]:.0f} delta {delta[i]:.3f}'
for a, c in list(zip(I, J))[:12]:
    i, j = idx[a], idx[c]; print('  edge', round(float(np.linalg.norm(X[i] - X[j])), 5), '|', kind(i), '||', kind(j))
# contacts-only variant: how many choices valid if M_p uses only the contact's own T-far set and near non-contacts get colour 5 (rule A) ...
cnt = 0; tot = 0
for phi in np.arange(0, 90, STEP):
    q = (((ba - phi) % 360) // 90).astype(int)
    for lab in itertools.permutations(range(3)):
        for cj in itertools.permutations(range(4), 3):
            c5 = np.zeros(n, bool)
            for t in range(3): c5 |= fapc[:, lab[t]] & (q == cj[t])
            idx = np.flatnonzero(c5); cnt += not adj[np.ix_(idx, idx)].any(); tot += 1
print(f'far-points-only Theorem R (rule B, M_v = far points T-far from contact v itself): valid {cnt}/{tot}')
