"""exact3b.py - exact rational versions of open3b's large-E sets, for agent ub (open3b).  Each set is shrunk by (1 - 2^-20) towards the
centre, rounded to the grid 2^-28, and verified EXACTLY in integers: |x|^2 <= r and all pairwise |x - y|^2 <= 1 (int64, no overflow).
Then E_T (expected number of closed cells of a Haar-random central simplex fan, centre 0, holding a pair at distance >= T) is ESTIMATED
on 4,000 fixed Haar rotations (seed 0) for T = 0.99, 0.999, 0.99999.  Output: exact/<name>.json {r, SCALE, points (ints), contacts_first3,
source, E_est}.  Usage: exact3b.py NAME r_num r_den contacts_first3(0|1) SOURCE.npy"""
import sys, json; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b
from fractions import Fraction
name, rn, rd, cf, src = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
SCALE = 2 ** 28; X = np.load(src)[:, :4].astype(float)
Xs = X * (1 - 2.0 ** -20); Z = np.rint(Xs * SCALE).astype(np.int64)
# exact checks
if rd <= 0 or rn < 0: raise SystemExit('bad r')
n2 = np.sum(Z * Z, 1)                                   # |Z_i| < SCALE, so n2 < 4 * 2^56 = 2^58 (int64-safe)
if not all(int(v) * rd <= rn * SCALE * SCALE for v in n2): raise SystemExit('ball check failed')   # Python ints: no overflow
worst = 0
for s in range(0, len(Z), 256):
    D = Z[s:s + 256, None, :] - Z[None, :, :]; d2 = np.sum(D * D, -1)
    worst = max(worst, int(d2.max()))
if np.abs(Z).max() >= SCALE: raise SystemExit('coordinate bound violated')   # keeps d2 < 16 * 2^56 = 2^60 (int64-safe)
if worst > SCALE * SCALE: raise SystemExit('diameter check failed')
Xe = Z / SCALE
E5 = np.eye(5) - 0.2; U_, S_, Vt = np.linalg.svd(E5); V5 = U_[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
rng = np.random.default_rng(0); NR = 4000
M_ = rng.normal(size=(NR, 4, 4)); Qs, Rs = np.linalg.qr(M_); Qs = Qs * np.sign(np.diagonal(Rs, axis1=1, axis2=2))[:, None, :]
DIRS = np.einsum('kd,ned->nke', V5, Qs)
def _inc(s):
    S = np.einsum('pd,nkd->npk', Xe, DIRS[s:s + 100]); return S >= S.max(2, keepdims=True) - 1e-9
inc = np.concatenate([_inc(s) for s in range(0, NR, 100)])        # closed cells (NR, n, 5) bool
D2 = c3b.dist2(Xe).astype(np.float32); E = {}
for T in (0.99, 0.999, 0.99999):
    I, J = np.nonzero(np.triu(D2 >= T * T - 1e-12, 1)); bad = np.zeros((NR, 5), bool)
    for s in range(0, len(I), 300):
        bad |= np.any(inc[:, I[s:s + 300]] & inc[:, J[s:s + 300]], 1)
    E[str(T)] = round(float(bad.sum(1).mean()), 4)
out = {'r': f'{rn}/{rd}', 'SCALE': SCALE, 'n': int(len(Z)), 'contacts_first3': bool(cf), 'source': src,
       'note': 'exact: |x|^2 <= r and |x-y|^2 <= 1 verified in integers (coordinates = points/SCALE); shrunk by 1-2^-20 so the first three '
               'points (approximate contacts, if contacts_first3) lie slightly inside the sphere; E_est = estimates on 4,000 Haar rotations (seed 0), closed cells, centre 0',
       'E_est': E, 'points': Z.tolist()}
json.dump(out, open(f'Borsuk/agents/open3b/exact/{name}.json', 'w'))
print(f'{name}: n {len(Z)} r {rn}/{rd} exact checks passed (max |x-y|^2 = {worst / SCALE / SCALE:.12f}); E_est {E}', flush=True)
