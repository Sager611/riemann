"""crux_geo.py - shared helpers for the crux adversaries (agent crux): contacts, neighbour parametrisation, exact edges, TRI2."""
import itertools, numpy as np
R = np.sqrt(1 / 3); ang = np.radians([90, 210, 330]); P2 = np.c_[R * np.cos(ang), R * np.sin(ang)]; P = np.c_[P2, np.zeros((3, 2))]
rng = np.random.default_rng(0)
def seed(s):
    global rng; rng = np.random.default_rng(s)
def inside(x, tol=1e-12): return x @ x <= 1 / 3 + tol and np.all(np.sum((P - x) ** 2, 1) <= 1 + tol)
def nbr(k, t, d, ps):
    i, j = [m for m in range(3) if m != k]
    mu = np.zeros(3); mu[k] = -d; mu[i] = (1 + d) * (1 - t); mu[j] = (1 + d) * t; nu2 = 1 - 2 * d - mu @ mu
    if nu2 < 0: return None
    bb = np.sqrt(nu2 / 2); return np.r_[mu @ P2, bb * np.cos(ps), bb * np.sin(ps)]
def nbr_in_arc(k, arc, tries=300):
    for _ in range(tries):
        t = rng.uniform(0, 1); d = rng.choice([0.0, rng.uniform(0, 0.02), rng.uniform(0, 0.15)])
        z = nbr(k, t, d, np.radians(rng.uniform(arc[0], arc[1])))
        if z is not None and inside(z, 1e-9): return z
    return None
def nbr_adjacent(k, y, want_arc=(0, 360), tries=3000):
    for _ in range(tries):
        t = rng.uniform(0, 1) if rng.uniform() < 0.6 else rng.choice([rng.uniform(0, 0.1), rng.uniform(0.9, 1)])
        d = rng.choice([0.0, rng.uniform(0, 0.02), rng.uniform(0, 0.15)])
        z0 = nbr(k, t, d, 0.0)
        if z0 is None: continue
        a = z0[:2]; rb = np.linalg.norm(z0[2:]); by = y[2:]; nby = np.linalg.norm(by)
        need = 1 - np.sum((y[:2] - a) ** 2)
        if rb < 1e-9 or nby < 1e-9: continue
        c = (nby ** 2 + rb ** 2 - need) / (2 * nby * rb)
        if abs(c) > 1: continue
        for sg in (1, -1):
            th = np.arctan2(by[1], by[0]) + sg * np.arccos(c)
            if (np.degrees(th) - want_arc[0]) % 360 >= want_arc[1] - want_arc[0]: continue
            z = np.r_[a, rb * np.cos(th), rb * np.sin(th)]
            if inside(z, 1e-9) and abs(np.sum((z - y) ** 2) - 1) < 1e-9: return z
    return None
def graph(X):
    D2 = np.sum((X[:, None] - X[None]) ** 2, 2); A = np.abs(D2 - 1) < 1e-9; np.fill_diagonal(A, False); return A, D2
def dirs(X):
    b = X[:, 2:]; nb = np.linalg.norm(b, axis=1); return np.degrees(np.arctan2(b[:, 1], b[:, 0])) % 360, nb
def tri2_ok(X, A):
    pa, nb = dirs(X); n = len(X)
    crit = sorted(set([(v + e) % 360 for v in pa[nb > 1e-12] for e in (1e-6, -1e-6)] + [0.0]))
    for p_, q_ in itertools.permutations(range(3), 2):
        r_ = 3 - p_ - q_
        for al in crit:
            quarter = np.where(nb > 1e-12, ((pa - al) % 360 // 90).astype(int), -1)
            for jq in (1, 2, 3):
                col = np.where(quarter >= 0, quarter, -1); col[p_] = 0; col[q_] = jq; col[r_] = 4
                for k, jj in ((p_, 0), (q_, jq)):
                    for y in np.flatnonzero(A[k]):
                        if y > 2 and quarter[y] == jj: col[y] = 4
                free = [c for c in range(4) if c not in (0, jq)][0]; col[(quarter < 0) & (np.arange(n) > 2)] = free
                if not np.any(A & (col[:, None] == col[None])): return True
    return False
def linked_gaps(X, A):
    pa, nb = dirs(X)
    N = [[y for y in np.flatnonzero(A[k]) if y > 2 and nb[y] > 1e-12] for k in range(3)]
    out = {}
    for v, w in itertools.permutations(range(3), 2):
        L = [y for y in N[v] if any(A[y, z] for z in N[w])]
        d = np.sort(pa[L]) if L else np.array([])
        if len(d) == 0: out[(v, w)] = (360.0, 0.0)
        else:
            dd = np.r_[d, d[0] + 360]; i = int(np.argmax(np.diff(dd))); out[(v, w)] = (float(dd[i + 1] - dd[i]), float(dd[i]))
    return out
