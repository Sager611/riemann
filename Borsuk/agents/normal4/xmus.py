# xmus.py SET.npy EPSDEG : vertex-minimal UNSAT core of the eps-conflict graph (deletion filter), H' test of xconf.py
import numpy as np, sys, json
from pysat.solvers import Cadical153
import xconf_lib as xl
r = 1/3; R = np.sqrt(r)
X = np.load(sys.argv[1]); e = float(sys.argv[2]); n = len(X)
s = 2 * np.sin(np.radians(e) / 2) + 1e-6
def graph(idx):
    Y = X[idx]; m = len(Y)
    RM = [xl.rows_minus(Y, Y[i], r) for i in range(m)]
    act = [xl.ldp(*RM[i]) <= 1 + 1e-9 for i in range(m)]
    E = []
    for i in range(m):
        for j in range(i + 1, m):
            if not (act[i] and act[j]) or np.linalg.norm(Y[i] - Y[j]) < 2 - 2 * R - s - 1e-9: continue
            Ap, bp = xl.rows_plus(Y, Y[j], r, s)
            if xl.ldp(np.vstack([RM[i][0], Ap]), np.concatenate([RM[i][1], bp])) <= 1 + 1e-9: E.append((i, j))
    return act, E
def sat(idx):
    act, E = graph(idx); S = Cadical153()
    for i in range(len(idx)):
        if act[i]: S.add_clause([5 * i + c + 1 for c in range(5)])
    for (i, j) in E:
        for c in range(5): S.add_clause([-(5 * i + c + 1), -(5 * j + c + 1)])
    ok = S.solve(); S.delete(); return ok
# note: removing a point enlarges the other points' pessimistic cells (Omega_X grows), so cores are cores of the sub-SET
idx = list(range(n)); assert not sat(idx), 'SAT at this eps'
i = 0
while i < len(idx):
    t = idx[:i] + idx[i + 1:]
    if not sat(t): idx = t
    else: i += 1
Y = X[idx]
D = np.sqrt(((Y[:, None] - Y[None]) ** 2).sum(-1))
print(json.dumps({'set': sys.argv[1], 'eps': e, 'core': idx, 'size': len(idx), 'norms2': [round(float(v), 4) for v in (Y * Y).sum(1)], 'unit_pairs': int((np.abs(D - 1) < 1e-9).sum() // 2)}))
