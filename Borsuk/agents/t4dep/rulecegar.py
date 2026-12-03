"""rulecegar.py (agent t4dep): NUMERICAL search for a contact-dependent rule with NON-CONVEX parts (coloured power diagram:
several convex pieces per colour) whose continuous max part diameter is < 1 at one configuration.
CEGAR: sample X of Omega; SAT 5-colouring of X's far graph (|x - y| >= TS) with phases from the current rule; pieces: each point
goes to the current rule's best site of its colour, recoloured clusters get new sites; LP fit (max margin); SLP refinement of the
continuous max class diameter (cpd.slp); critical pairs of the continuous rule (maxdist per same-colour piece pair) join X.
Usage: rulecegar.py q01,..,q23 JSONL NS TS ITERS SEED OUTPREFIX [SLPIT] [MAXK]"""
import sys, os, json, time
import numpy as np
from scipy.optimize import linprog
from pysat.solvers import Glucose4
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4dlib import tet, omega_parts, starts, maxdist
from cpd import evaluate, slp, pieces

q = [float(v) for v in sys.argv[1].split(',')]; JS = sys.argv[2]; NS = int(sys.argv[3]); TS = float(sys.argv[4])
ITERS = int(sys.argv[5]); SEED = int(sys.argv[6]); OUT = sys.argv[7]
SLPIT = int(sys.argv[8]) if len(sys.argv) > 8 else 25; MAXK = int(sys.argv[9]) if len(sys.argv) > 9 else 80
X4, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X4, r); R = np.sqrt(r); rng = np.random.default_rng(SEED)
P4 = np.c_[X4, np.zeros(4)]; U = starts(24, 7); K = 5
best = None
for line in open(JS):
    try: d = json.loads(line)
    except Exception: continue
    if best is None or d['val'] < best['val']: best = d
theta = np.array(best['theta']); scol = list(best['col'])
v0, cm0, _ = evaluate(theta, scol, cen, r2, A0, b0, U)
print('start', best['kind'], best['K'], 'stored', round(best['val'], 6), 'evaluated', round(v0, 6), flush=True)


def boundary(n):
    D = rng.normal(size=(n, 4)); D /= np.linalg.norm(D, axis=1, keepdims=True); s = np.full(n, R)
    for p in P4:
        dp = D @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
    pos = D[:, 3] > 1e-12; s[pos] = np.minimum(s[pos], 0.5 / D[pos, 3]); return D * s[:, None]


def in_omega(x):
    return x @ x <= r + 1e-12 and all(((x - p) @ (x - p)) <= 1 + 1e-12 for p in P4) and x[3] <= 0.5 + 1e-12


X = np.vstack([boundary(NS), boundary(NS // 4) * rng.uniform(0, 1, size=(NS // 4, 1)) ** 0.25])
sat = Glucose4(); nfar = [0]
def var(p, k): return int(p) * K + int(k) + 1


def add_points(Y, start):
    """clauses for points start..len-1 (at-least-one + far pairs with all earlier points)."""
    n2 = (X * X).sum(1)
    for i in range(start, len(X)):
        sat.add_clause([var(i, k) for k in range(K)])
        d2 = n2[:i] + n2[i] - 2 * X[:i] @ X[i]
        for j in np.nonzero(d2 >= TS * TS)[0]:
            nfar[0] += 1
            for k in range(K): sat.add_clause([-var(int(j), k), -var(i, k)])


add_points(X, 0)
print('sample', len(X), 'far pairs', nfar[0], flush=True)


def labels(th, sc, Y):
    return np.argmax(Y @ th[:, :4].T + th[:, 4], axis=1)


def crit_pairs(th, sc, keep=0.004):
    P = pieces(th, sc, cen, r2, A0, b0); out = []; cm = [0.0] * K
    for c in range(K):
        M = [m for m in range(len(sc)) if sc[m] == c]
        for ia in range(len(M)):
            for ib in range(ia, len(M)):
                (BA, _), (BB, _) = P[M[ia]], P[M[ib]]
                bst, rows = maxdist(BA, BB, U, maxit=120)
                if rows is None: continue
                cm[c] = max(cm[c], bst)
                for row in rows:
                    if np.isfinite(row[0]) and row[0] >= 1 - keep: out.append((row[0], row[5:9].copy(), row[9:13].copy()))
    return max(cm), cm, out


bestv, bestth, bestcol = v0, theta.copy(), list(scol); t0 = time.time()
for it in range(ITERS):
    sl = labels(theta, scol, X); lab = np.array([scol[m] for m in sl])
    sat.set_phases([var(p, k) if lab[p] == k else -var(p, k) for p in range(len(X)) for k in range(K)])
    if not sat.solve():
        print('UNSAT: the sample admits no 5-colouring at TS', TS, '(ceiling for every rule)', flush=True); break
    model = set(l for l in sat.get_model() if l > 0)
    col = np.array([next(k for k in range(K) if var(p, k) in model) for p in range(len(X))])
    # assignment to pieces: best current site of the point's colour; recoloured points far from such sites -> new pieces
    th = theta.copy(); sc = list(scol); vals = X @ th[:, :4].T + th[:, 4]
    assign = np.zeros(len(X), int); newpts = {c: [] for c in range(K)}
    for p in range(len(X)):
        cand = [m for m in range(len(sc)) if sc[m] == col[p]]
        m = max(cand, key=lambda m: vals[p, m]); assign[p] = m
        if col[p] != lab[p]: newpts[col[p]].append(p)
    for c in range(K):
        left = set(newpts[c])
        while left and len(sc) < MAXK:
            s0 = left.pop(); comp = [s0]; stack = [s0]
            while stack:
                u = stack.pop(); near = [v for v in list(left) if np.linalg.norm(X[u] - X[v]) < 0.1]
                for v in near: left.discard(v); comp.append(v); stack.append(v)
            cen_ = X[comp].mean(0); th = np.vstack([th, np.r_[cen_ * 2, 0.0]]); sc.append(c); assign[comp] = len(sc) - 1
    Ks = len(sc); rows = []
    for p in range(len(X)):
        s_ = assign[p]
        for j in range(Ks):
            if sc[j] == col[p]: continue
            row = np.zeros(5 * Ks + 1); row[5 * s_:5 * s_ + 4] = -X[p]; row[5 * s_ + 4] = -1; row[5 * j:5 * j + 4] = X[p]
            row[5 * j + 4] = 1; row[-1] = 1; rows.append(row)
    res = linprog(np.r_[np.zeros(5 * Ks), -1.0], A_ub=np.array(rows), b_ub=np.zeros(len(rows)),
                  bounds=[(-10, 10)] * (5 * Ks) + [(None, 0.05)], method='highs')
    if res.status != 0 or res.x[-1] <= 1e-9:
        print('it', it, 'LP fit failed, margin', None if res.status != 0 else round(res.x[-1], 8), 'pieces', Ks, flush=True)
        fit = th
    else:
        fit = res.x[:5 * Ks].reshape(Ks, 5)
    fit, v, cm = slp(fit, sc, cen, r2, A0, b0, SLPIT, log=False)
    vv, cmv, cps = crit_pairs(fit, sc)
    theta, scol = fit, sc
    if vv < bestv: bestv, bestth, bestcol = vv, fit.copy(), list(sc); np.save(OUT + '_best.npy', np.c_[bestth, bestcol])
    added = 0
    for w, x, y in sorted(cps, key=lambda t: -t[0])[:40]:
        for z in (x, y):
            for jit in (0.0, 0.01, 0.01):
                z2 = z + jit * rng.normal(size=4)
                for _ in range(60):
                    if in_omega(z2): break
                    z2 = z2 * 0.999
                if in_omega(z2) and np.min(np.linalg.norm(X - z2, axis=1)) > 2e-3:
                    X = np.vstack([X, z2]); added += 1
    add_points(X, len(X) - added)
    print('it', it, 'pieces', len(sc), 'recoloured', int((col != lab).sum()), 'value', round(vv, 6), 'best', round(bestv, 6),
          'parts', np.round(cmv, 5).tolist(), 'sample', len(X), 'far', nfar[0], 'added', added, round(time.time() - t0, 1), 's',
          flush=True)
    if bestv < 1 - 1e-4:
        print('RULE BELOW 1 FOUND', bestv, flush=True)
print('done best', bestv, flush=True)
