"""Vertex-method test for power cells powd:BETA on an explicit weight box (agent p7cert; numerical).
Polytope P(B, [R0, R1], H) in s-space (s_ab = 1 - |p_a - p_b|^2) containing every five-contact configuration with lam in the box B,
r in [R0, R1] and eta_m > H for all m (Lemma P deep rest):  0 <= s_ab <= 1 - (H/min(hi_a, hi_b))^2;  sum s <= (2 - 5R0)/(3R0 - 1);
sum_b lo_b s_ab <= 1 - 2R0 - lo_a;  sum_b hi_b s_ab >= 1 - 2R1 - hi_a  (identity lam_a = 1 - 2r - sum_b lam_b s_ab);
sum_{a<b} lo_a lo_b s_ab <= min(sum hi_a hi_b, (1 - sum lo^2)/2) - R0;  sum_{a<b} hi_a hi_b s_ab >= (1 - sum hi^2)/2 - R1  (r = sum lam lam (1 - s)).
Vertices by cddlib; shared-multiplier minimax (powvert.vmm) over sampled directions, refined.  Prints JSON.
Usage: pbox2.py R0 R1 H BETA CELL NSAMP SEED NREF lo0 hi0 lo1 hi1 ... lo4 hi4"""
import sys, json, numpy as np, cdd
sys.path.insert(0, 'Borsuk/agents/p7cert')
from powvert import Vtx, vmm, unit, Emat
from scipy.optimize import minimize
a = sys.argv; R0, R1, H, BETA = map(float, a[1:5]); CELL, NS, SEED, NREF = map(int, a[5:9])
lo = np.array([float(v) for v in a[9::2]]); hi = np.array([float(v) for v in a[10::2]])
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]; K = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return K[(min(i, j), max(i, j))]
D5 = (2 - 5 * R0) / (3 * R0 - 1); rows = []
def ge(coef, rhs): rows.append([-rhs] + list(coef))
for k, (i, j) in enumerate(PR):
    e = np.zeros(10); e[k] = 1; ge(e, 0); ge(-e, -(1 - (H / min(hi[i], hi[j])) ** 2))
ge(-np.ones(10), -D5)
for i in range(5):
    cl = np.zeros(10); ch = np.zeros(10)
    for j in range(5):
        if j != i: cl[kk(i, j)] = lo[j]; ch[kk(i, j)] = hi[j]
    ge(-cl, -(1 - 2 * R0 - lo[i])); ge(ch, 1 - 2 * R1 - hi[i])
ll = np.array([lo[i] * lo[j] for i, j in PR]); hh = np.array([hi[i] * hi[j] for i, j in PR])
ge(-ll, -(min(hh.sum(), (1 - np.sum(lo ** 2)) / 2) - R0)); ge(hh, (1 - np.sum(hi ** 2)) / 2 - R1)
gen = cdd.copy_generators(cdd.polyhedron_from_matrix(cdd.matrix_from_array(rows, rep_type=cdd.RepType.INEQUALITY)))
V = [np.array(g[1:], float) for g in gen.array if g[0] == 1]
if not V: print(json.dumps({'empty': True, 'box': [lo.tolist(), hi.tolist()], 'cell': CELL})); sys.exit()
perm = [CELL] + [i for i in range(5) if i != CELL]; inv = {p: q for q, p in enumerate(perm)}
def relabel(s):
    t = np.zeros(10)
    for k, (i, j) in enumerate(PR): t[kk(inv[i], inv[j])] = s[k]
    return t
Vs = [Vtx(relabel(s), BETA, False) for s in V]
rv = [V_.r for V_ in Vs]
E0 = Emat(np.zeros(10)); rng = np.random.default_rng(SEED); samp = []
for t in range(NS):
    d = unit(rng.normal(size=4), E0); v, z = vmm(Vs, d); samp.append((v, d, z))
samp.sort(key=lambda u: -u[0]); ref = []
for v, d, z in samp[:NREF]:
    res = minimize(lambda u: -vmm(Vs, unit(u, E0), z)[0], d, method='Nelder-Mead', options={'maxfev': 150, 'xatol': 1e-5, 'fatol': 1e-8})
    ref.append(max(v, vmm(Vs, unit(res.x, E0))[0]))
print(json.dumps({'r': [R0, R1], 'H': H, 'beta': BETA, 'cell': CELL, 'box': [lo.tolist(), hi.tolist()], 'nvert': len(V),
                  'r_range_verts': [round(min(rv), 4), round(max(rv), 4)], 'maxV_sampled': round(samp[0][0], 5), 'maxV_refined': round(max(ref), 5) if ref else None}))
