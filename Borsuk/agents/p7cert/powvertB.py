"""Vertex method for power cells powd:beta on the region B(sigma) = {s : 0 <= s_k <= sigma, sum s <= dmax} (no short edge).
The complement A = U_k {s_k >= sigma} (one short edge) is left to a cap rule.  Numerical.
Usage: powvertB.py R0 BETA SIGMA NSAMP SEED [NREF]"""
import sys, json, itertools, numpy as np
sys.path.insert(0, 'Borsuk/agents/p7cert')
from powvert import Vtx, vmm, unit, Emat
def verts(sig, D):
    out = []
    m = 0
    while sig * m <= D + 1e-15 and m <= 10:
        for S in itertools.combinations(range(10), m):
            s = np.zeros(10); s[list(S)] = sig; out.append(s)
            rest = D - sig * m
            if 1e-12 < rest < sig - 1e-12:
                for j in range(10):
                    if j not in S:
                        t = s.copy(); t[j] = rest; out.append(t)
        m += 1
    return out
if __name__ == '__main__':
    r0, beta, sig, nsamp, seed = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    nref = int(sys.argv[6]) if len(sys.argv) > 6 else 5
    D = (2 - 5*r0) / (3*r0 - 1)
    SV = verts(min(sig, D), D)
    Vs = [Vtx(s, beta, False) for s in SV]
    E0 = Emat(np.zeros(10)); rng = np.random.default_rng(seed); samp = []
    for i in range(nsamp):
        d = unit(np.sort(rng.normal(size=4))[::-1], E0); v, z = vmm(Vs, d); samp.append((v, d, z))
    samp.sort(key=lambda t: -t[0]); refined = []
    from scipy.optimize import minimize
    for v, d, z in samp[:nref]:
        res = minimize(lambda u: -vmm(Vs, unit(np.sort(u)[::-1], E0), z)[0], d, method='Nelder-Mead', options={'maxfev': 200, 'xatol': 1e-6, 'fatol': 1e-9})
        dd = unit(np.sort(res.x)[::-1], E0); vv, zz = vmm(Vs, dd)
        per = np.array([vmm([V], dd)[0] for V in Vs]); top = np.argsort(-per)[:3]
        refined.append({'V': round(vv, 6), 'd': [round(x, 4) for x in dd], 'perVtxMax': round(per.max(), 5),
                        'topVtx': [[round(x, 3) for x in SV[i] if x > 0] for i in top]})
    refined.sort(key=lambda t: -t['V'])
    print(json.dumps({'r0': r0, 'beta': beta, 'sigma': sig, 'dmax': round(D, 4), 'nvert': len(SV), 'max_sampled_V': round(samp[0][0], 6), 'refined': refined[:2]}))
