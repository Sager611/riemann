"""Vertex-method feasibility on a stretched simplex Delta'(A, B) = conv{0, A e_01, B e_k (k != 01)} (agent dr5; numerical).
Rule: W_a(s) = BETA*D_a(s) + KAP*s_01*[a in {0,1}]  (sorted labelling; pair 01 = light pair).  Cell i relabelled to 0.
Value V(d) = min over shared multipliers of max over the 11 vertices of G+(d) + G-(-d) - |d|_E (powvert.vmm).  Usage:
vtest.py A B BH,BL,GL,KAP,K0 NSAMP NREF SEED CELLS [CIRC]   (light a in {0,1}: W_a = BL*(D_0+D_1)/2 + GL*D_a + KAP*s_01 + K0; heavy: BH*D_a)"""
import sys, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/p7cert')
from powvert import Vtx, vmm, unit, Emat
from scipy.optimize import minimize
a = sys.argv; A, B = map(float, a[1:3]); BH, BL, GL, KAP, K0 = map(float, a[3].split(',')); NS, NREF, SEED = int(a[4]), int(a[5]), int(a[6]); CELLS = [int(c) for c in a[7].split(',')]
CIRC = len(a) > 8 and a[8] == '1'; BETA = BH
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]; K = {pr: k for k, pr in enumerate(PR)}
def kk(i, j): return K[(min(i, j), max(i, j))]
verts = [np.zeros(10), A * np.eye(10)[0]] + [B * np.eye(10)[k] for k in range(1, 10)]
def W(s):
    D = np.zeros(5)
    for k, (p, q) in enumerate(PR): D[p] += s[k]; D[q] += s[k]
    w = BH * D; avg = (D[0] + D[1]) / 2
    for a_ in (0, 1): w[a_] = BL * avg + GL * D[a_] + KAP * s[0] + K0
    return w
rng = np.random.default_rng(SEED); out = {'A': A, 'B': B, 'rule': [BH, BL, GL, KAP, K0], 'circ': CIRC}
for i in CELLS:
    perm = [i] + [b for b in range(5) if b != i]; inv = {p: q for q, p in enumerate(perm)}
    Vs = []
    for s in verts:
        t = np.zeros(10)
        for k, (p, q) in enumerate(PR): t[kk(inv[p], inv[q])] = s[k]
        V = Vtx(t, 0.0, CIRC); w = W(s); V.c = np.array([(w[perm[j + 1]] - w[perm[0]]) / 2 for j in range(4)]); Vs.append(V)
    E0 = Emat(np.mean([V.s for V in Vs], 0)); samp = []
    for t in range(NS):
        d = unit(rng.normal(size=4), E0); v, z = vmm(Vs, d); samp.append((v, d, z))
    samp.sort(key=lambda u: -u[0]); ref = []
    for v, d, z in samp[:NREF]:
        res = minimize(lambda u: -vmm(Vs, unit(u, E0), z)[0], d, method='Nelder-Mead', options={'maxfev': 120, 'xatol': 1e-5, 'fatol': 1e-8})
        ref.append(max(v, vmm(Vs, unit(res.x, E0))[0]))
    out['cell%d' % i] = [round(samp[0][0], 5), round(max(ref), 5) if ref else None]
print(json.dumps(out), flush=True)


