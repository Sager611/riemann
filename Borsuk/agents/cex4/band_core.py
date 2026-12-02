import numpy as np, json, sys
from pysat.solvers import Cadical153
S = np.load(sys.argv[1]); t = float(sys.argv[2]); HI = 1 - 1e-9
N = len(S); D = np.sqrt(np.maximum(((S[:, None] - S[None]) ** 2).sum(-1), 0)); iu = np.triu_indices(N, 1); d = D[iu]
band = ((d >= t) & (d <= HI)) | ((np.abs(d - 1) <= 1e-9) & (iu[0] < 3) & (iu[1] < 3))
U, V = iu[0][band], iu[1][band]; K = 5; v = lambda i, c: i * K + c + 1; sel = lambda i: N * K + i + 1
s = Cadical153()
for i in range(N): s.add_clause([-sel(i)] + [v(i, c) for c in range(K)])
for a, b in zip(U.tolist(), V.tolist()):
    for c in range(K): s.add_clause([-v(a, c), -v(b, c)])
assm = [sel(i) for i in range(N)]
for it in range(6):
    ok = s.solve(assumptions=assm)
    if ok: print('SAT'); break
    core = sorted(set(abs(l) - N * K - 1 for l in s.get_core())); assm = [sel(i) for i in core]
print('core size', len(core))
# greedy minimisation: try removing points one at a time
cur = list(core)
for i in list(cur):
    trial = [j for j in cur if j != i]
    if not s.solve(assumptions=[sel(j) for j in trial]): cur = trial
print('minimal core size', len(cur))
C = S[cur]; R2 = 1/3
# w-coordinates in the EQ frame: mu = barycentric of a w.r.t. contacts (first 3 rows), nu = sqrt2 * (x3, x4)
P = S[:3, :2]; A = np.vstack([P.T, np.ones(3)])
mu = np.linalg.solve(A, np.vstack([C[:, :2].T, np.ones(len(C))])).T; nu = np.sqrt(2) * C[:, 2:]
rad = (C * C).sum(1)
sub = np.isin(iu[0], cur) & np.isin(iu[1], cur) & band
print('edges in minimal core', int(sub.sum()), 'contacts in core', [i for i in cur if i < 3])
print('on sphere', int((rad > R2 - 1e-6).sum()), 'of', len(cur))
np.save(sys.argv[3], np.array(cur))
for i, j in enumerate(cur[:80]):
    print(j, 'mu', np.round(mu[i], 3).tolist(), '|nu| %.3f' % np.linalg.norm(nu[i]), 'nu-angle %.1f' % (np.degrees(np.arctan2(nu[i][1], nu[i][0])) % 360), '|x|^2 %.4f' % rad[i])
