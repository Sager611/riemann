"""surgopt.py (agent t4dep): NUMERICAL local search for non-convex contact-dependent rules (coloured power diagrams) by surgery:
for a critical endpoint z of part k whose farthest distance to another part j is < the current value, add a site of colour j whose
piece is a thin cap of Omega around z (l_new = max_i l_i(z) + delta + lam * n.(x - z), n = outer normal of Omega at z), then
re-optimise all sites (cpd.slp); keep improvements.  Usage: surgopt.py q01,..,q23 JSONL ROUNDS SLPIT OUT.npy [DEPTH]"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4dlib import tet, omega_parts, starts, maxdist, Body
from cpd import pieces, evaluate, slp
q = [float(v) for v in sys.argv[1].split(',')]; ROUNDS = int(sys.argv[3]); SLPIT = int(sys.argv[4]); OUT = sys.argv[5]
DEPTH = float(sys.argv[6]) if len(sys.argv) > 6 else 0.01
X4, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X4, r); U = starts(48, 7); P4 = np.c_[X4, np.zeros(4)]
best = None
for line in open(sys.argv[2]):
    d = json.loads(line)
    if best is None or d['val'] < best['val']: best = d
th = np.array(best['theta']); col = list(best['col'])
val, cm, _ = evaluate(th, col, cen, r2, A0, b0, U); print('start', best['kind'], len(col), round(val, 6), flush=True)


def normal(z):
    n = np.zeros(4)
    if abs(z @ z - r) < 1e-6: n += z / np.linalg.norm(z)
    for p in P4:
        if abs((z - p) @ (z - p) - 1) < 1e-6: n += (z - p)
    if abs(z[3] - 0.5) < 1e-7: n += np.array([0, 0, 0, 1.0])
    return n / np.linalg.norm(n) if np.linalg.norm(n) > 0 else None


def farthest(P, z, j, col_):
    B = Body(z[None, :], np.array([1e-8]), np.zeros((0, 4)), np.zeros(0)); f = 0.0
    for m in range(len(col_)):
        if col_[m] != j: continue
        b_, _ = maxdist(B, P[m][0], U, maxit=150, xA=z.copy()); f = max(f, b_ - 1e-4)
    return f


def endpoints(th_, col_, cm_, tol=3e-4):
    P = pieces(th_, col_, cen, r2, A0, b0); out = []
    for k in range(5):
        M = [m for m in range(len(col_)) if col_[m] == k]
        for a in M:
            for b in M:
                if b < a: continue
                bst, rows = maxdist(P[a][0], P[b][0], U, maxit=150)
                if rows is None: continue
                for row in rows:
                    if np.isfinite(row[0]) and row[0] >= cm_[k] - tol:
                        for z in (row[5:9], row[9:13]):
                            if all(np.linalg.norm(z - e[0]) > 1e-4 for e in out): out.append((z.copy(), k))
    return P, out


t0 = time.time()
for rd in range(ROUNDS):
    P, ends = endpoints(th, col, cm)
    cands = []
    for z, k in ends:
        for j in range(5):
            if j == k: continue
            f = farthest(P, z, j, col)
            if f < val - 2e-3: cands.append((f, z, k, j))
    cands.sort(key=lambda t: t[0])
    print('round', rd, 'value', round(val, 6), 'sites', len(col), 'endpoints', len(ends), 'surgery candidates', len(cands), round(time.time() - t0, 1), 's', flush=True)
    if not cands: print('no surgery possible: local optimum'); break
    improved = False
    if os.environ.get('BATCH'):
        th2 = th.copy(); col2 = list(col); used = []
        for f, z, k, j in cands:
            if any(np.linalg.norm(z - u) < 1e-3 for u in used): continue
            n = normal(z)
            if n is None: continue
            used.append(z); lz = th[:, :4] @ z + th[:, 4]; lam = 10 * max(np.linalg.norm(th[:, :4], axis=1).max(), 1.0)
            th2 = np.vstack([th2, np.r_[lam * n, lz.max() + lam * DEPTH - lam * (n @ z)]]); col2.append(j)
        v1, cm1, _ = evaluate(th2, col2, cen, r2, A0, b0, U)
        th3, v3, cm3 = slp(th2, col2, cen, r2, A0, b0, SLPIT, log=False)
        print('   batch surgery: inserted', len(used), 'after insert', round(v1, 6), 'after slp', round(v3, 6), flush=True)
        if v3 < val - 1e-6: th, col, val, cm = th3, col2, v3, cm3; improved = True; np.save(OUT, np.c_[th, col])
        if not improved: print('batch surgery did not improve'); break
        continue
    for f, z, k, j in cands[:6]:
        n = normal(z)
        if n is None: continue
        lz = th[:, :4] @ z + th[:, 4]; lam = 10 * max(np.linalg.norm(th[:, :4], axis=1).max(), 1.0)
        new = np.r_[lam * n, lz.max() + lam * DEPTH - lam * (n @ z)]
        th2 = np.vstack([th, new]); col2 = col + [j]
        v1, cm1, _ = evaluate(th2, col2, cen, r2, A0, b0, U)
        th3, v3, cm3 = slp(th2, col2, cen, r2, A0, b0, SLPIT, log=False)
        print('   surgery part', k, '->', j, 'farthest', round(f, 4), 'after insert', round(v1, 6), 'after slp', round(v3, 6), flush=True)
        if v3 < val - 1e-6:
            th, col, val, cm = th3, col2, v3, cm3; improved = True; np.save(OUT, np.c_[th, col]); break
    if not improved: print('no improving surgery among the top candidates'); break
print('final', round(val, 6), 'sites', len(col), flush=True)
