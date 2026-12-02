# pairconf.py S.npy [EPSDEG,...] -- fixed position rules with a normal margin (SINGULAR.md s8): graph G_eps on points of Omega_3
# (r = 1/3; FRAME=1 adds the frame balls B(+-e3/2,1), B(-e4/2,1)): y ~ y' iff |y - y'| <= 1 and the PAIR-LENSES
# L_{y'}(y) = {u : y - u in Omega cap B(y',1)}, L_y(y') come within eps of antipodal. Superset test (sound for SAT): s = 2 sin(eps/2) + 1e-6,
# system {y - u in Omega cap B(y',1), y' + u in (Omega cap B(y,1)) + sB} has a point of norm <= 1 (exact at eps = 0). 5-colourability by CaDiCaL.
import numpy as np, sys, json, os, time
from pysat.solvers import Cadical153
import xconf_lib as xl
r = 1/3; R = np.sqrt(r)
P = np.array([[1/np.sqrt(3), 0, 0, 0], [-1/(2*np.sqrt(3)), 0.5, 0, 0], [-1/(2*np.sqrt(3)), -0.5, 0, 0]])
FR = os.environ.get('FRAME', '0') == '1'
C = np.vstack([P, [[0, 0, .5, 0], [0, 0, -.5, 0], [0, 0, 0, -.5]]]) if FR else P
X = np.load(sys.argv[1]); n = len(X)
EPS = [float(e) for e in (sys.argv[2].split(',') if len(sys.argv) > 2 else '0,1,2,4,8'.split(','))]
t0 = time.time()
def rows_minus(y):          # y - u in B(0,R) cap B(c,1), c in C
    D = y[None] - C; return np.vstack([y[None], D]), np.r_[(y @ y + 1 - r) / 2, (D * D).sum(1) / 2]
def rows_plus(y, s):        # y + u in (B(0,R) cap B(c,1)) + sB
    D = y[None] - C; return np.vstack([-y[None], -D]), np.r_[(y @ y + 1 - (R + s) ** 2) / 2, ((D * D).sum(1) + 1 - (1 + s) ** 2) / 2]
Dm = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
RM = [rows_minus(X[i]) for i in range(n)]
act = np.array([xl.ldp(*RM[i]) <= 1 + 1e-9 for i in range(n)])
res = {'set': sys.argv[1], 'n': n, 'active': int(act.sum()), 'frame': FR, 'runs': []}
for e in sorted(EPS):
    s = 2 * np.sin(np.radians(e) / 2) + (1e-6 if e > 0 else 0.0)
    I, J = np.nonzero(np.triu((Dm >= 2 - 2 * R - s - 1e-9) & (Dm <= 1 + 1e-9), 1))
    E_ = []
    for i, j in zip(I, J):
        if not (act[i] and act[j]): continue
        d = X[i] - X[j]; dd = d @ d
        Am, bm = RM[i]; Ap, bp = rows_plus(X[j], s)
        # mutual rows: y - u in B(y',1): <d,u> >= dd/2 ; y' + u in B(y,1)+sB: <d,u> >= (dd + 1 - (1+s)^2)/2  (weaker, implied)
        A = np.vstack([Am, Ap, d[None]]); b = np.r_[bm, bp, dd / 2]
        if xl.ldp(A, b) <= 1 + 1e-9: E_.append((int(i), int(j)))
    S = Cadical153()
    for i in range(n):
        if act[i]: S.add_clause([int(5 * i + c + 1) for c in range(5)])
    for (i, j) in E_:
        for c in range(5): S.add_clause([-(5 * i + c + 1), -(5 * j + c + 1)])
    for k in range(3):
        if act[k] and np.allclose(X[k], P[k]): S.add_clause([5 * k + k + 1])
    sat = S.solve(); S.delete()
    res['runs'].append({'eps': e, 'pairs': int(len(I)), 'edges': len(E_), 'sat': bool(sat), 'sec': round(time.time() - t0, 1)})
    print(json.dumps(res['runs'][-1]), flush=True)
    if not sat: break
print(json.dumps(res), flush=True)
