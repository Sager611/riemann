"""Edge-plane colouring test (notes/edgeplane.md).  For a finite X on S^3 with all <x,y> >= t (t = cos theta < 0) and an
edge q~p: colour 5 = B5 + {p} with B5 = {x : <x,m> > cos(theta/2)}, m = (p+q)/|p+q|; others by half-open quarters of the
direction of the projection onto Pi = {p,q}^perp, rotated so that q's quarter misses D_q = directions of N(q)-{p}.
Numerical check of the colouring on generated sets.  Usage: edgeplane.py THETA N SEEDS"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/sph/code')
from sphgen import greedy, edges, nrm

def frame(p, q):
    Q, _ = np.linalg.qr(np.stack([p, q], 1), mode='complete')
    return Q[:, 2], Q[:, 3]

def try_edge(X, t, nb, q, p, tolB=1e-9, tolP=1e-9):
    th = np.arccos(t); m = nrm(X[p] + X[q]); h0 = np.cos(th / 2)
    e1, e2 = frame(X[p], X[q])
    n = len(X); col = -np.ones(n, int)
    B5 = (X @ m > h0 + tolB)
    col[B5] = 4; col[p] = 4
    pi = np.stack([X @ e1, X @ e2], 1); ang = np.degrees(np.arctan2(pi[:, 1], pi[:, 0])) % 360
    small = np.linalg.norm(pi, axis=1) < tolP
    Dq = sorted(ang[y] for y in nb[q] if y != p)
    if any(small[y] for y in nb[q] if y != p):
        return None, 'special nbr of q'
    if len(Dq) == 0:
        gap, start = 360.0, 0.0
    else:
        d = np.diff(np.r_[Dq, Dq[0] + 360]); k = int(np.argmax(d)); gap = d[k]; start = Dq[k]
    if gap <= 90 + 1e-7:
        return None, 'gap %.3f' % gap
    phi0 = (start + (gap - 90) / 2) % 360      # quarter 0 = [phi0, phi0+90) inside the gap
    for x in range(n):
        if col[x] >= 0 or x == q: continue
        if small[x]:
            return None, 'special point %d' % x
        col[x] = int(((ang[x] - phi0) % 360) // 90)
    col[q] = 0
    return col, 'ok'

def check(col, E):
    return [(i, j) for i, j in E if col[i] == col[j]]

if __name__ == '__main__':
    theta, N, S = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    stats = {'sets': 0, 'edges_tot': 0, 'all_edges_ok': 0, 'some_edge_ok': 0, 'bad_colourings': 0, 'fail_reasons': {}}
    for s in range(S):
        X, t = greedy(theta, N, s)
        E = edges(X, t); nb = {i: [] for i in range(len(X))}
        for i, j in E: nb[i].append(j); nb[j].append(i)
        if not E: continue
        stats['sets'] += 1; stats['edges_tot'] += len(E)
        nok = 0
        for (i, j) in E:
            for (q, p) in ((i, j), (j, i)):
                col, why = try_edge(X, t, nb, q, p)
                if col is None:
                    stats['fail_reasons'][why.split()[0]] = stats['fail_reasons'].get(why.split()[0], 0) + 1; continue
                bad = check(col, E)
                if bad:
                    stats['bad_colourings'] += 1
                    if stats['bad_colourings'] <= 3:
                        i0, j0 = bad[0]; print('BAD', s, q, p, bad[:3], float(X[i0] @ X[j0]), t, file=sys.stderr)
                else:
                    nok += 1
        stats['some_edge_ok'] += nok > 0; stats['all_edges_ok'] += nok == 2 * len(E)
        stats.setdefault('maxdeg', 0); stats['maxdeg'] = max(stats['maxdeg'], max(len(v) for v in nb.values()))
    print(json.dumps({'theta': theta, 'N': N, **stats}))
