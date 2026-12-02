"""Shared-multiplier vertex-method value on a weight-box polytope (vertex list from pbox_verts.py) for the power cell of CELL.
Usage: pbox_run.py VERTS.json BOX BETA CELL NSAMP SEED [NREF]   Numerical."""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/p7cert')
from powvert import Vtx, vmm, unit, Emat
from scipy.optimize import minimize
J = json.load(open(sys.argv[1])); BOX, BETA, CELL, NS, SEED = sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
NREF = int(sys.argv[7]) if len(sys.argv) > 7 else 3
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]; K = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return K[(min(i, j), max(i, j))]
perm = [CELL] + [i for i in range(5) if i != CELL]; inv = {p: q for q, p in enumerate(perm)}
def relabel(s):
    t = np.zeros(10)
    for k, (i, j) in enumerate(PR): t[kk(inv[i], inv[j])] = s[k]
    return t
Vs = [Vtx(relabel(np.array(s)), BETA, False) for s in J['boxes'][BOX]]
E0 = Emat(np.zeros(10)); rng = np.random.default_rng(SEED); samp = []
for t in range(NS):
    d = unit(rng.normal(size=4), E0); v, z = vmm(Vs, d); samp.append((v, d, z))
samp.sort(key=lambda u: -u[0]); ref = []
for v, d, z in samp[:NREF]:
    res = minimize(lambda u: -vmm(Vs, unit(u, E0), z)[0], d, method='Nelder-Mead', options={'maxfev': 120, 'xatol': 1e-5, 'fatol': 1e-8})
    dd = unit(res.x, E0); ref.append(vmm(Vs, dd)[0])
print(json.dumps({'r0': J['r0'], 'box': BOX, 'beta': BETA, 'cell': CELL, 'nvert': len(Vs), 'maxV_sampled': round(samp[0][0], 5), 'maxV_refined': round(max(ref), 5)}))
