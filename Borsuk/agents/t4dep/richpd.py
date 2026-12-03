"""richpd.py (agent t4dep): NUMERICAL test whether non-convex coloured power diagrams (several convex pieces per colour) beat the
best convex 5-cell power diagram at one configuration.  Start: best K = 5 rule from a cpdsearch JSONL.  Sample Omega (boundary +
interior); SAT 5-colouring of the sample's far graph at threshold TC with phases = the rule's labels (stays close to it); each
recoloured patch (cluster) gets an extra site of its colour; LP fit of all sites to the colouring; cpd.slp refinement of the continuous
max class diameter.  Usage: richpd.py q01,..,q23 JSONL NS TC SEED ITERS OUT.npy [PATCHR]"""
import sys, os, json, time
import numpy as np
from scipy.optimize import linprog
from pysat.solvers import Glucose4
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4dlib import tet, omega_parts, starts
from cpd import evaluate, slp

q = [float(v) for v in sys.argv[1].split(',')]; JS = sys.argv[2]; NS = int(sys.argv[3]); TC = float(sys.argv[4])
SEED = int(sys.argv[5]); ITERS = int(sys.argv[6]); OUT = sys.argv[7]; PR = float(sys.argv[8]) if len(sys.argv) > 8 else 0.12
X, r, lam = tet(q); cen, r2, A0, b0 = omega_parts(X, r); R = np.sqrt(r); rng = np.random.default_rng(SEED)
best = None
for line in open(JS):
    try: d = json.loads(line)
    except Exception: continue
    if d.get('K') == 5 and (best is None or d['val'] < best['val']): best = d
th0 = np.array(best['theta']); col0 = list(best['col']); print('start rule', best['kind'], round(best['val'], 6), flush=True)
U = starts(24, 7)
v0, cm0, _ = evaluate(th0, col0, cen, r2, A0, b0, U); print('re-evaluated', round(v0, 6), np.round(cm0, 5).tolist(), flush=True)
P4 = np.c_[X, np.zeros(4)]


def boundary(n):
    D = rng.normal(size=(n, 4)); D /= np.linalg.norm(D, axis=1, keepdims=True); s = np.full(n, R)
    for p in P4:
        dp = D @ p; s = np.minimum(s, dp + np.sqrt(dp * dp + 1 - p @ p))
    pos = D[:, 3] > 1e-12; s[pos] = np.minimum(s[pos], 0.5 / D[pos, 3]); return D * s[:, None]


S = np.vstack([boundary(NS), boundary(NS // 3) * rng.uniform(0, 1, size=(NS // 3, 1)) ** 0.25])
n = len(S); lab = np.argmax(S @ th0[:, :4].T + th0[:, 4], axis=1); lab = np.array([col0[m] for m in lab])
n2 = (S * S).sum(1); far = []
for i0 in range(0, n, 300):
    d2 = n2[i0:i0 + 300, None] + n2[None] - 2 * S[i0:i0 + 300] @ S.T
    ii, jj = np.nonzero(d2 >= TC * TC)
    far += [(i0 + i, j) for i, j in zip(ii, jj) if i0 + i < j]
viol = sum(1 for i, j in far if lab[i] == lab[j])
print('sample', n, 'far pairs', len(far), 'violated by the rule', viol, flush=True)
K = 5
def var(p, k): return p * K + k + 1
sat = Glucose4()
for p in range(n): sat.add_clause([var(p, k) for k in range(K)])
for i, j in far:
    for k in range(K): sat.add_clause([-var(i, k), -var(j, k)])
sat.set_phases([var(p, k) if lab[p] == k else -var(p, k) for p in range(n) for k in range(K)])
if not sat.solve():
    print('UNSAT: no 5-colouring of the sample at TC', TC, flush=True); sys.exit(0)
model = set(l for l in sat.get_model() if l > 0)
colr = np.array([next(k for k in range(K) if var(p, k) in model) for p in range(n)])
ch = np.nonzero(colr != lab)[0]; print('recoloured points', len(ch), flush=True)
# patches: clusters of recoloured points of the same colour (single linkage at radius PR)
sites = [th0[m] for m in range(5)]; scol = list(col0); assign = np.array([col0.index(c) for c in lab])
for c in range(K):
    idx = [p for p in ch if colr[p] == c]
    left = set(idx)
    while left:
        seed = left.pop(); comp = [seed]; stack = [seed]
        while stack:
            u = stack.pop()
            near = [v for v in list(left) if np.linalg.norm(S[u] - S[v]) < PR]
            for v in near: left.discard(v); comp.append(v); stack.append(v)
        sites.append(np.r_[S[comp].mean(0) * 3, 0.0]); scol.append(c); assign[comp] = len(sites) - 1
for p in range(n):
    if colr[p] == lab[p]: assign[p] = col0.index(colr[p])
Ks = len(sites); print('sites', Ks, 'colours', scol, flush=True)
# LP fit: l_{assign(p)}(p) - l_j(p) >= delta for all j with scol[j] != colr[p]
rows = []
for p in range(n):
    s_ = assign[p]
    for j in range(Ks):
        if scol[j] == colr[p]: continue
        row = np.zeros(5 * Ks + 1); row[5 * s_:5 * s_ + 4] = -S[p]; row[5 * s_ + 4] = -1; row[5 * j:5 * j + 4] = S[p]
        row[5 * j + 4] = 1; row[-1] = 1; rows.append(row)
res = linprog(np.r_[np.zeros(5 * Ks), -1.0], A_ub=np.array(rows), b_ub=np.zeros(len(rows)),
              bounds=[(-10, 10)] * (5 * Ks) + [(None, 1)], method='highs')
if res.status != 0 or res.x[-1] <= 1e-9:
    print('LP fit failed (margin', None if res.status != 0 else res.x[-1], ')', flush=True); sys.exit(0)
th = res.x[:5 * Ks].reshape(Ks, 5); print('LP margin', round(res.x[-1], 6), flush=True)
v1, cm1, _ = evaluate(th, scol, cen, r2, A0, b0, U); print('fitted rule', round(v1, 6), np.round(cm1, 5).tolist(), flush=True)
t0 = time.time(); th, val, cm = slp(th, scol, cen, r2, A0, b0, ITERS)
print('final', round(val, 6), np.round(cm, 5).tolist(), 'sites', Ks, 'time', round(time.time() - t0, 1), flush=True)
np.save(OUT, np.c_[th, scol])
