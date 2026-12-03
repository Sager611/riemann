"""joint2.py — joint search for the 2-frame ATLAS {aligned fan U, power diagram of the contacts} with per-K choice of frame and offsets
(agent open5b). NUMERICAL. The atlas fails on K at level T iff K contains blockers for BOTH frames (Theorem KKM per frame), i.e. an admissible
union of two 10-point blocking sets. Variables: contacts P (frame U = Procrustes frame: M = P^T U symmetric PD), blocker (b, X) per frame,
r, T. Modes: maxT (r fixed) / maxr (T fixed). Constraints as joint.py plus the 100 distances between the two blockers.
Usage: joint2.py MODE FIXVAL SEED_SOL.json NSTART SEED OUT.json [DMIN]"""
import sys, json, time, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import U, PAIRS, CP, bary, facet_dists, align
from rotblock import tau, sample_omega
NV = 20 + 2 * 44 + 2
IR, IT = NV - 2, NV - 1
def off(f): return 20 + 44 * f          # block of frame f: b (4) then X (40)
def unpack(z):
    P = z[:20].reshape(5, 4)
    bl = [(np.r_[0.0, z[off(f):off(f) + 4]], z[off(f) + 4:off(f) + 44].reshape(10, 4)) for f in range(2)]
    return P, bl, z[IR], z[IT]
class Atlas:
    def __init__(s, mode, fixval, gamma=2e-4, slack=1e-7, eps_in=1e-6, lamfloor=1e-3, dmin=0.0, cslack=1e-7):
        s.mode, s.fixval, s.gamma, s.slack, s.eps_in, s.lamfloor, s.dmin, s.cslack = mode, fixval, gamma, slack, eps_in, lamfloor, dmin, cslack
    def eq(s, z):
        P, bl, r, T = unpack(z); M = P.T @ U
        return np.array(list((P ** 2).sum(1) - r) + [M[j, k] - M[k, j] for j in range(4) for k in range(j + 1, 4)] + [(T - s.fixval) if s.mode == 'maxr' else (r - s.fixval)])
    def eq_jac(s, z):
        P, bl, r, T = unpack(z); J = np.zeros((12, NV))
        for t in range(5): J[t, 4 * t:4 * t + 4] = 2 * P[t]; J[t, IR] = -1
        row = 5
        for j in range(4):
            for k in range(j + 1, 4):
                for t in range(5): J[row, 4 * t + j] += U[t, k]; J[row, 4 * t + k] -= U[t, j]
                row += 1
        J[11, IT if s.mode == 'maxr' else IR] = 1
        return J
    def ineq(s, z):
        P, bl, r, T = unpack(z); o = []
        o += [1 - s.cslack - ((P[a] - P[c]) ** 2).sum() for a, c in CP]
        lam, _ = bary(P); o += list(lam - s.lamfloor); o += list(facet_dists(P) - s.dmin)
        for f, (b, X) in enumerate(bl):
            V = U if f == 0 else P
            o += list(r - s.eps_in - (X ** 2).sum(1))
            o += list((1 - s.slack - ((X[:, None, :] - P[None]) ** 2).sum(2)).ravel())
            for i in range(10):
                si = i % 5
                for t in range(5):
                    if t != si: o.append(X[i] @ (V[si] - V[t]) + b[si] - b[t] - s.gamma)
            o += [1 - s.slack - ((X[i] - X[j]) ** 2).sum() for i, j in PAIRS]
            o += [((X[k] - X[k + 5]) ** 2).sum() - T * T for k in range(5)]
            o += [1 - ((X[k] - X[k + 5]) ** 2).sum() for k in range(5)]
        X0, X1 = bl[0][1], bl[1][1]
        o += list((1 - s.slack - ((X0[:, None, :] - X1[None]) ** 2).sum(2)).ravel())
        return np.array(o)
    def ineq_jac(s, z):
        P, bl, r, T = unpack(z); rows = []
        def R(): v = np.zeros(NV); rows.append(v); return v
        for a, c in CP:
            v = R(); d = P[a] - P[c]; v[4 * a:4 * a + 4] = -2 * d; v[4 * c:4 * c + 4] = 2 * d
        lam, G = bary(P); Gi = np.linalg.inv(G)
        for si in range(5):
            v = R()
            for t in range(5):
                for k in range(4): v[4 * t + k] = -Gi[si, k] * lam[t]
        h = 1e-7; p0 = P.ravel(); Jd = np.zeros((5, 20))
        for k in range(20):
            e = np.zeros(20); e[k] = h; Jd[:, k] = (facet_dists((p0 + e).reshape(5, 4)) - facet_dists((p0 - e).reshape(5, 4))) / (2 * h)
        for m in range(5):
            v = R(); v[:20] = Jd[m]
        for f, (b, X) in enumerate(bl):
            V = U if f == 0 else P; o0 = off(f); ix = lambda i: o0 + 4 + 4 * i
            for i in range(10):
                v = R(); v[ix(i):ix(i) + 4] = -2 * X[i]; v[IR] = 1
            for i in range(10):
                for t in range(5):
                    v = R(); d = X[i] - P[t]; v[ix(i):ix(i) + 4] = -2 * d; v[4 * t:4 * t + 4] += 2 * d
            for i in range(10):
                si = i % 5
                for t in range(5):
                    if t == si: continue
                    v = R(); v[ix(i):ix(i) + 4] = V[si] - V[t]
                    if si >= 1: v[o0 + si - 1] += 1
                    if t >= 1: v[o0 + t - 1] -= 1
                    if f == 1: v[4 * si:4 * si + 4] += X[i]; v[4 * t:4 * t + 4] -= X[i]
            for i, j in PAIRS:
                v = R(); d = X[i] - X[j]; v[ix(i):ix(i) + 4] = -2 * d; v[ix(j):ix(j) + 4] = 2 * d
            for k in range(5):
                v = R(); d = X[k] - X[k + 5]; v[ix(k):ix(k) + 4] = 2 * d; v[ix(k + 5):ix(k + 5) + 4] = -2 * d; v[IT] = -2 * T
            for k in range(5):
                v = R(); d = X[k] - X[k + 5]; v[ix(k):ix(k) + 4] = -2 * d; v[ix(k + 5):ix(k + 5) + 4] = 2 * d
        X0, X1 = bl[0][1], bl[1][1]
        for a in range(10):
            for c in range(10):
                v = R(); d = X0[a] - X1[c]; v[off(0) + 4 + 4 * a:off(0) + 8 + 4 * a] = -2 * d; v[off(1) + 4 + 4 * c:off(1) + 8 + 4 * c] = 2 * d
        return np.array(rows)
    def solve(s, z0, maxiter=800):
        obj = IT if s.mode == 'maxT' else IR
        res = minimize(lambda z: -z[obj], z0, jac=lambda z: -np.eye(NV)[obj], method='SLSQP',
                       constraints=[{'type': 'eq', 'fun': s.eq, 'jac': s.eq_jac}, {'type': 'ineq', 'fun': s.ineq, 'jac': s.ineq_jac}],
                       options={'maxiter': maxiter, 'ftol': 1e-12})
        z = res.x; P, bl, r, T = unpack(z); M = P.T @ U
        info = {'eqviol': float(np.abs(s.eq(z)).max()), 'ineqmin': float(s.ineq(z).min()), 'Mmin_eig': float(np.linalg.eigvalsh((M + M.T) / 2).min()),
                'lam_min': float(bary(P)[0].min()), 'd': float(facet_dists(P).min()), 'r': float(r), 'T': float(T)}
        return z, info
if __name__ == '__main__':
    mode, fixval, seedf, ns, seed, out = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
    dmin = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
    D = json.load(open(seedf)); P = np.array(D['P']); r0 = D['r']
    X = np.array(D['X']) if 'X' in D else None; b = np.array(D['b']) if 'b' in D else None
    if mode == 'maxT':
        sc = np.sqrt(fixval / r0); P = P * sc; X = X * sc; r0 = fixval
    rng = np.random.default_rng(seed); Z = sample_omega(rng, P, r0, 30000); best = (-1, None, None); t0 = time.time()
    for k in range(ns):
        if 'blockers' in D:
            B0, B1 = D['blockers']; z0 = np.zeros(NV); z0[:20] = P.ravel()
            z0[off(0):off(0) + 4] = np.array(B0['b'])[1:] - B0['b'][0]; z0[off(0) + 4:off(0) + 44] = (np.array(B0['X']) * (np.sqrt(fixval / D['r']) if mode == 'maxT' else 1)).ravel()
            z0[off(1):off(1) + 4] = np.array(B1['b'])[1:] - B1['b'][0]; z0[off(1) + 4:off(1) + 44] = (np.array(B1['X']) * (np.sqrt(fixval / D['r']) if mode == 'maxT' else 1)).ravel()
            z0[IR] = r0; z0[IT] = D['T'] if mode == 'maxT' else 1.0
            if k > 0: z0[20:IR] += 0.003 * rng.normal(size=IR - 20)
        else:
            tp, zp = tau(P, P / np.linalg.norm(P, axis=1, keepdims=True), r0, rng, 4, Z=Z, stop=0.95)
            if zp is None: continue
            bp = zp[:4] * np.sqrt(r0) / 1.0                                   # offsets for the unnormalised frame P (|p| = sqrt r)
            z0 = np.zeros(NV); z0[:20] = P.ravel(); z0[off(0):off(0) + 4] = (b - b[0])[1:]; z0[off(0) + 4:off(0) + 44] = X.ravel()
            z0[off(1):off(1) + 4] = bp; z0[off(1) + 4:off(1) + 44] = zp[4:44]; z0[IR] = r0; z0[IT] = 0.9
        pr = Atlas(mode, fixval, dmin=dmin)
        z, info = pr.solve(z0)
        ok = info['ineqmin'] > -1e-7 and info['eqviol'] < 1e-9 and info['Mmin_eig'] > 0
        val = info['T'] if mode == 'maxT' else info['r']
        print(json.dumps({'k': k, 'ok': ok, **{q: round(v, 6) for q, v in info.items()}, 'sec': round(time.time() - t0, 1)}), flush=True)
        if ok and val > best[0]: best = (val, z, info)
    if best[1] is not None:
        P2, bl, r, T = unpack(best[1])
        json.dump({'P': P2.tolist(), 'blockers': [{'b': b_.tolist(), 'X': X_.tolist()} for b_, X_ in bl], 'r': float(r), 'T': float(T), 'info': best[2]}, open(out, 'w'))
    print('BEST', mode, fixval, best[0])

