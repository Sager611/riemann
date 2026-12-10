# xconf.py SET.npy [EPSDEG,...] -- normal-margin test of H' (SINGULAR.md s3) on a finite crux set X (r = 1/3).
# L_X(y) = {u in S^3 : y - u in Omega_X}, Omega_X = B(0,R) cap /\_{z in X} B(z,1) (contacts are members of X).
# eps-conflict(y,y') <=> some u in L_X(y), w in L_X(y') with angle(u,-w) < eps. Superset test (sound for SAT => margin >= eps):
# s = 2 sin(eps/2) + 1e-6; the system {y-u in Omega_X, y'+u in (Omega_X)^{+s}} has a point of norm <= 1 (rows redundant on the caps dropped).
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, sys, time, json, os
from pysat.solvers import Cadical153
import xconf_lib as xl
r = float(os.environ.get('RR', 1/3)); R = np.sqrt(r)
X = np.load(sys.argv[1]); n = len(X)
EPS = [float(e) for e in (sys.argv[2].split(',') if len(sys.argv) > 2 else '0.5,2,5,10,15,20,25,30,35,40'.split(','))]
t0 = time.time()
RM = [xl.rows_minus(X, X[i], r) for i in range(n)]
act = np.array([xl.ldp(*RM[i]) <= 1 + 1e-9 for i in range(n)])
Dm = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
Cn = [i for i in range(n) if abs(X[i] @ X[i] - r) < 1e-9]
tri = None
for a in Cn:
    for b_ in Cn:
        if b_ <= a or abs(Dm[a, b_] - 1) > 1e-9: continue
        for c in Cn:
            if c <= b_ or abs(Dm[a, c] - 1) > 1e-9 or abs(Dm[b_, c] - 1) > 1e-9: continue
            if np.linalg.norm(X[a] + X[b_] + X[c]) < 1e-9: tri = (a, b_, c); break
        if tri: break
    if tri: break
res = {'set': sys.argv[1], 'n': n, 'active': int(act.sum()), 'tri': tri, 'runs': []}
best = None; col = None
for e in sorted(EPS):
    s = 2 * np.sin(np.radians(e) / 2) + 1e-6
    I, J = np.nonzero(np.triu(Dm >= 2 - 2 * R - s - 1e-9, 1))
    E_ = []
    for i, j in zip(I, J):
        if not (act[i] and act[j]): continue
        Am, bm = RM[i]; Ap, bp = xl.rows_plus(X, X[j], r, s)
        if xl.ldp(np.vstack([Am, Ap]), np.concatenate([bm, bp])) <= 1 + 1e-9: E_.append((i, j))
    S = Cadical153()
    for i in range(n):
        if act[i]: S.add_clause([int(5 * i + c + 1) for c in range(5)])
    for (i, j) in E_:
        for c in range(5): S.add_clause([int(-(5 * i + c + 1)), int(-(5 * j + c + 1))])
    if tri:
        for k, v in enumerate(tri):
            if act[v]: S.add_clause([int(5 * v + k + 1)])
    sat = S.solve()
    if sat:
        m = set(l for l in S.get_model() if l > 0); col = [next((c for c in range(5) if 5 * i + c + 1 in m), -1) for i in range(n)]
    S.delete()
    res['runs'].append({'eps': e, 'pairs_tested': int(len(I)), 'edges': len(E_), 'sat': bool(sat), 'sec': round(time.time() - t0, 1)})
    print(json.dumps(res['runs'][-1]), flush=True)
    if sat: best = e; np.save(os.environ.get('COLOUT', (_paths_os.path.join(_paths_tmp(), 'xconf_col.npy'))), np.array(col))
    else: break
res['best_eps_sat'] = best
print(json.dumps(res), flush=True)
