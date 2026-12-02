"""Feasibility of the vertex method for power cells (crux rule powd:beta, weights w_a = beta*D_a, D_a = sum_b s_ab).
Cell of p_0 in a-coordinates: a_j >= c_j(s) = beta (D_j - D_0)/2, |x-p_j| <= 1 (j=0..4), optionally circumball |x-o|^2 <= r.
Dual bound (multipliers nu, theta, t00, tc >= 0):  G = <w,eps>/2 - <nu,c> + Theta + t00 + [w'Ew - 2 tc <w,eps> + 4 tc^2 r(s)]/(4 Theta'),
w = d + nu - 2 theta, Theta' = Theta + t00 + tc;  convex in s (r(s) = eps'E^-1 eps/4 is convex), so the 11 vertices of Delta suffice.
V(d) = min_shared max_v [G_v(d) + G_v(-d) - |d|_{E_v}]  (needs < 0 for all d).   Usage: powvert.py R0 BETA CIRC NSAMP SEED [NREF]
Numerical only."""
import sys, json, numpy as np
from scipy.optimize import minimize
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
def Emat(s):
    Q = np.zeros((5,5))
    for k,(a,b) in enumerate(PR): Q[a,b] = Q[b,a] = 1 - s[k]
    E = np.zeros((4,4))
    for j in range(4):
        for k in range(4): E[j,k] = Q[0,j+1] if j == k else (Q[0,j+1] + Q[0,k+1] - Q[j+1,k+1]) / 2
    return E
class Vtx:
    def __init__(s, sv, beta, circ):
        s.s = np.asarray(sv, float); s.E = Emat(s.s); s.eps = np.diag(s.E).copy(); s.Ei = np.linalg.inv(s.E)
        s.r = s.eps @ s.Ei @ s.eps / 4; D = np.zeros(5)
        for k,(a,b) in enumerate(PR): D[a] += s.s[k]; D[b] += s.s[k]
        s.c = beta * (D[1:] - D[0]) / 2; s.circ = circ
def G(V, m, d):
    nu, th, t00 = m[:4], m[4:8], m[8]; tc = m[9] if V.circ else 0.0
    w = d + nu - 2*th; Th = th.sum(); Tp = Th + t00 + tc
    Ew = V.E @ w; we = w @ V.eps; Q = w @ Ew - 2*tc*we + 4*tc*tc*V.r
    val = we/2 - nu @ V.c + Th + t00 + Q/(4*Tp)
    gw = V.eps/2 + (Ew - tc*V.eps)/(2*Tp); dQ = Q/(4*Tp*Tp); g = np.empty(10)
    g[:4] = gw - V.c; g[4:8] = -2*gw + 1 - dQ; g[8] = 1 - dQ; g[9] = ((-2*we + 8*tc*V.r)/(4*Tp) - dQ) if V.circ else 0.0
    return val, g
def vmm(Vs, d, z0=None):
    nv = len(Vs); nrm = np.array([np.sqrt(d @ V.E @ d) for V in Vs]); cache = {}
    def F(z):
        key = z.tobytes()
        if key not in cache:
            out = np.empty(nv); J = np.zeros((nv, 21))
            for i, V in enumerate(Vs):
                gp, Jp = G(V, z[:10], d); gm, Jm = G(V, z[10:20], -d); out[i] = gp + gm - nrm[i]; J[i,:10] = Jp; J[i,10:20] = Jm
            cache.clear(); cache[key] = (out, J)
        return cache[key]
    def cf(z): return z[20] - F(z)[0]
    def cj(z): J = F(z)[1]; return np.c_[-J[:, :20], np.ones(nv)]
    A = np.zeros((2, 21)); A[0, 4:10] = 1; A[1, 14:20] = 1
    cons = [{'type': 'ineq', 'fun': cf, 'jac': cj}, {'type': 'ineq', 'fun': lambda z: A @ z - 1e-7, 'jac': lambda z: A}]
    circ = Vs[0].circ; bnds = [(0, None)] * 20 + [(None, None)]
    if not circ: bnds[9] = (0, 0); bnds[19] = (0, 0)
    if z0 is None:
        z0 = np.r_[[0.05]*4, [0.1]*4, 0.1, 0.1 if circ else 0, [0.05]*4, [0.1]*4, 0.1, 0.1 if circ else 0, 0.0]
    z0 = z0.copy(); z0[20] = F(z0)[0].max()
    best = None
    for it in range(3):
        res = minimize(lambda z: z[20], z0, jac=lambda z: np.eye(21)[20], method='SLSQP', bounds=bnds, constraints=cons, options={'maxiter': 500, 'ftol': 1e-12})
        z = np.maximum(res.x, 0); z[20] = res.x[20]
        val = F(np.r_[z[:20], 0.0])[0].max()   # rigorous-style: true max at the returned multipliers
        if best is None or val < best[0]: best = (val, z)
        if res.success: break
        z0 = z + 0.01
    return best
def vertices(r0, beta, circ, extra=None):
    dmax = (2 - 5*r0) / (3*r0 - 1)
    Vs = [Vtx(np.zeros(10), beta, circ)] + [Vtx(dmax*np.eye(10)[k], beta, circ) for k in range(10)]
    return Vs, dmax
def unit(d, E0): return d / np.sqrt(d @ E0 @ d)
if __name__ == '__main__':
    r0, beta, circ, nsamp, seed = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3] == '1', int(sys.argv[4]), int(sys.argv[5])
    nref = int(sys.argv[6]) if len(sys.argv) > 6 else 6
    Vs, dmax = vertices(r0, beta, circ); E0 = Vs[0].E; rng = np.random.default_rng(seed)
    samp = []
    for i in range(nsamp):
        d = np.sort(rng.normal(size=4))[::-1]; d = unit(d, E0); v, z = vmm(Vs, d); samp.append((v, d, z))
    samp.sort(key=lambda t: -t[0])
    refined = []
    for v, d, z in samp[:nref]:
        def negV(u):
            dd = unit(np.sort(u)[::-1], E0); return -vmm(Vs, dd, z)[0]
        res = minimize(negV, d, method='Nelder-Mead', options={'maxfev': 300, 'xatol': 1e-6, 'fatol': 1e-9})
        dd = unit(np.sort(res.x)[::-1], E0); vv, zz = vmm(Vs, dd)
        per = [vmm([V], dd)[0] for V in Vs]
        refined.append({'V': round(vv, 6), 'd': [round(x, 5) for x in dd], 'per_vertex_true': [round(x, 5) for x in per]})
    refined.sort(key=lambda t: -t['V'])
    print(json.dumps({'r0': r0, 'beta': beta, 'circ': circ, 'dmax': round(dmax, 6), 'nsamp': nsamp, 'max_sampled_V': round(samp[0][0], 6),
                      'refined': refined[:3]}))
