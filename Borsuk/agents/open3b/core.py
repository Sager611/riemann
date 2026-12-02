"""core.py - point-minimal UNSAT core of the t-far 5-colouring problem (deletion-based) for a given set (open3b).
Usage: core.py SET.npy t"""
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from pysat.solvers import Cadical153
X = np.load(sys.argv[1]); t = float(sys.argv[2])
def colourable(idx):
    Y = X[idx]; D2 = c3b.dist2(Y); E = np.argwhere(np.triu(D2 >= t * t - 1e-12, 1))
    s = Cadical153(); v = lambda i, c: 5 * int(i) + c + 1
    for i in range(len(Y)): s.add_clause([v(i, c) for c in range(5)])
    for i, j in E:
        for c in range(5): s.add_clause([-v(i, c), -v(j, c)])
    ok = s.solve(); s.delete(); return ok
idx = list(range(len(X)))
assert not colourable(idx), 'set is colourable at t'
# keep contacts first; delete others greedily
i = len(idx) - 1
while i >= 0:
    trial = idx[:i] + idx[i + 1:]
    if not colourable(trial): idx = trial
    i -= 1
print('core size', len(idx), 'indices', idx)
Y = X[idx]; np.save(sys.argv[1].replace('.npy', f'_core{t}.npy'), Y)
D = np.sqrt(c3b.dist2(Y)); P = c3b.P
for j, y in enumerate(Y):
    a = y[:2]; b = y[2:]
    print(f'{j:2d} |x|^2={y@y:.4f} W-ang {np.degrees(np.arctan2(a[1],a[0])):7.1f} |a| {np.linalg.norm(a):.3f} b-ang {np.degrees(np.arctan2(b[1],b[0])):7.1f} |b| {np.linalg.norm(b):.3f} d(contacts) {np.round(np.sqrt(np.sum((y-P)**2,1)),3)} far-deg {int(np.sum(D[j] >= t))}')

