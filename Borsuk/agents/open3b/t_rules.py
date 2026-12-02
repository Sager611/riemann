"""t_rules.py - structural restriction tests (open3b): which restricted colouring families exist on hard instances.
Families (rotation alpha over critical angles, quarters Q_j = [alpha + 90j, alpha + 90(j+1))):
 F1 'quarterX': every non-contact point with b != 0 that is NOT adjacent to a contact gets its quarter colour (colours 0..3 = quarters, 4 = extra);
     contacts and contact neighbours free (SAT).
 F2 'quarterAll-but-moved': every non-contact point gets its quarter colour except N(p) cap Q_j and N(q) cap Q_j' (TRI2 moved sets), which are free.
"""
import sys, glob, itertools; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
def quarters(X, alpha):
    b = X[:, 2:]; ang = (np.degrees(np.arctan2(b[:, 1], b[:, 0])) - alpha) % 360
    q = (ang // 90).astype(int); q[np.linalg.norm(b, axis=1) < 1e-12] = -1; return q
def crit_angles(X):
    b = X[:, 2:]; ang = np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 90
    a = np.unique(np.round(ang, 9)); mids = (a + np.roll(a, -1)) / 2; mids[-1] = ((a[-1] + a[0] + 90) / 2) % 90
    return mids
def nbr_sets(X, E):
    n = len(X); N = [set() for _ in range(n)]
    for i, j in E: N[i].add(j); N[j].add(i)
    return N
def test_F1(X, E, N):
    n = len(X); cn = set().union(*[N[k] for k in range(3)]) | {0, 1, 2}
    for alpha in crit_angles(X):
        q = quarters(X, alpha); fix = {}
        for i in range(3, n):
            if i not in cn and q[i] >= 0: fix[i] = int(q[i])
        # quarter colours are 0..3; contacts may take any colour; contacts mutually distinct handled by edges
        col = c3b.sat_colour(n, E, 5, fix=fix)
        if col is not None: return alpha, col
    return None, None
def test_F2(X, E, N):
    n = len(X)
    for (pp, qq, rr) in itertools.permutations(range(3)):
        for alpha in crit_angles(X):
            q = quarters(X, alpha)
            for j in range(4):
                for jj in range(4):
                    if jj == j: continue
                    moved = {i for i in N[pp] if i > 2 and q[i] == j} | {i for i in N[qq] if i > 2 and q[i] == jj}
                    fix = {pp: j, qq: jj, rr: 4}
                    for i in range(3, n):
                        if i not in moved and q[i] >= 0: fix[i] = int(q[i])
                    col = c3b.sat_colour(n, E, 5, fix=fix)
                    if col is not None: return (pp, qq, rr, alpha, j, jj), col
    return None, None
if __name__ == '__main__':
    sets = [('cex435', c3b.load_q3('Borsuk/agents/open3/cex_points.txt'))] + [(f.split('/')[-1], np.load(f)) for f in sorted(glob.glob('Borsuk/agents/cex4/aws/dc_*_Y.npy'))]
    for name, X in sets:
        E = c3b.edges(X, 1e-7); N = nbr_sets(X, E)
        a1, c1 = test_F1(X, E, N)
        r2, c2 = test_F2(X, E, N)
        print(name, len(X), 'edges', len(E), 'F1', 'OK' if c1 is not None else 'FAIL', 'F2', 'OK %s' % (r2,) if c2 is not None else 'FAIL', flush=True)

