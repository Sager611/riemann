# P15: contact-simplex witnesses.  For u, sample extra contact points (P4, P5) allowed by the ABPR descent
# (|P|^2 = rho, pairwise distances <= 1, x4 <= 1/2, 0 in int conv(P1..P5), facet F = conv(P1..P4) nearest to 0 among the
# facets of the 4-simplex, triangle T = conv(P1..P3) nearest to c_F among the facets of F), plus the d0 = 3 case
# (P4 in {x4 = 0}, 0 in relint conv(P1..P4), T nearest facet).  Report the spread and the best sampled fan of
# H(u) ∩ B(P4,1) [∩ B(P5,1)].
import os as _paths_os
import numpy as np, sys, json, time, ctypes
sys.path.insert(0, 'Borsuk/code')
from p5_T import H_params
from p6_pd import interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
u = json.loads(sys.argv[1]); nconf, seed = int(sys.argv[2]), int(sys.argv[3]); rng = np.random.default_rng(seed)
rho, P = H_params(u); R = np.sqrt(rho); cut = [(np.array([0, 0, 0, 1.0]), 0.5)]
def aff_dist(pt, pts):   # distance from pt to the affine hull of pts
    A = (pts[1:] - pts[0]).T; x, *_ = np.linalg.lstsq(A, pt - pts[0], rcond=None); return float(np.linalg.norm(A @ x + pts[0] - pt)), A @ x + pts[0]
def ok5(Q):   # Q: 5x4 contact simplex P1..P5
    if np.any(d2(Q, Q) > 1 + 1e-12) or np.any(Q[:, 3] > 0.5): return False
    M = np.vstack([Q.T, np.ones(5)]); th = np.linalg.solve(M, np.r_[0, 0, 0, 0, 1.0])
    if np.any(th <= 0): return False
    hs = [aff_dist(np.zeros(4), np.delete(Q, j, 0))[0] for j in range(5)]
    if hs[4] > min(hs) + 1e-12: return False
    hF, cF = aff_dist(np.zeros(4), Q[:4])
    gs = [aff_dist(cF, np.delete(Q[:4], k, 0))[0] for k in range(4)]
    return gs[3] <= min(gs) + 1e-12
def ok4(Q):   # Q: 4x4, d0 = 3
    if np.any(d2(Q, Q) > 1 + 1e-12) or abs(Q[3, 3]) > 1e-9: return False
    M = np.vstack([Q[:, :3].T, np.ones(4)]); th = np.linalg.solve(M, np.r_[0, 0, 0, 1.0])
    if np.any(th <= 0): return False
    hs = [aff_dist(np.zeros(4), np.delete(Q, j, 0))[0] for j in range(4)]
    return hs[3] <= min(hs) + 1e-12
def sph(y): return R * y / np.linalg.norm(y)
# d0 = 4: random walk from many random starts (rejection), d0 = 3: rejection in the 3-flat
conf5, conf4 = [], []; t0 = time.time(); tries = 0
while (len(conf5) < nconf) and tries < 4_000_000:
    tries += 1; Q = np.vstack([P, sph(rng.normal(size=4)), sph(rng.normal(size=4))])
    if ok5(Q): conf5.append(Q[3:].copy())
tries4 = 0
while len(conf4) < nconf and tries4 < 400_000:
    tries4 += 1; y = rng.normal(size=4); y[3] = 0; Q = np.vstack([P, sph(y)])
    if ok4(Q): conf4.append(Q[3:].copy())
print(json.dumps({'u': u, 'rho': round(float(rho), 5), 'h': round(float(P[0, 2]), 5), 'd0=4 found': len(conf5), 'tries': tries, 'd0=3 found': len(conf4), 'tries4': tries4, 'sec': round(time.time() - t0)}), flush=True)
lib_c = ctypes.CDLL((_paths_os.environ.get('RIEMANN_PATH_D7B91EE370', 'input-d7b91ee370.dylib'))); lib_c.worst.restype = ctypes.c_long
P_ = lambda a: a.ctypes.data_as(ctypes.c_void_p)
def bestfan(Pall, nb=3000, starts=3, lo=0.85):
    S = np.concatenate([boundary(rho, Pall, cut, nb, rng), interior(rho, Pall, cut, nb // 5, rng)]).astype(np.float32); n = len(S)
    I, J, DD = [], [], []
    for i0 in range(0, n, 500):
        d = d2(S[i0:i0 + 500], S); a, b = np.nonzero(d >= lo * lo); m = (i0 + a) < b; I.append((i0 + a[m]).astype(np.int32)); J.append(b[m].astype(np.int32)); DD.append(np.sqrt(d[a[m], b[m]]))
    I, J, DD = np.concatenate(I), np.concatenate(J), np.concatenate(DD); o = np.argsort(-DD); I, J, DD = np.ascontiguousarray(I[o]), np.ascontiguousarray(J[o]), DD[o]
    S = np.ascontiguousarray(S); alive = np.ones(n, np.uint8); lab = np.zeros(n, np.uint8)
    def phi(z):
        E = np.ascontiguousarray(SIMP @ rot(z[:6]).T, dtype=np.float64); c = np.ascontiguousarray(z[6:], dtype=np.float64)
        k = lib_c.worst(ctypes.c_int(n), P_(S), P_(E), P_(c), P_(alive), ctypes.c_long(len(I)), P_(I), P_(J), P_(lab))
        return float(DD[k]) if k >= 0 else lo
    best = 9
    for rs in range(starts):
        z = np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]; f = phi(z); sig = np.r_[np.full(6, 0.3), np.full(4, 0.03)]
        for it in range(300):
            Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q) for q in Z]; o = int(np.argmin(fs))
            if fs[o] < f: z, f = Z[o], fs[o]
            else: sig *= 0.95
            if sig[0] < 1e-3: break
        best = min(best, f)
    return best, float(DD[0])
if nconf: print(json.dumps({'base_body_best_fan': [round(x, 4) for x in bestfan(P)]}), flush=True)
for name, confs in (('d0=4', conf5), ('d0=3', conf4)):
    if not confs: continue
    C = np.array(confs); print(json.dumps({name: 'spread', 'P4_min': np.round(C[:, 0].min(0), 3).tolist(), 'P4_max': np.round(C[:, 0].max(0), 3).tolist()} | ({'P5_min': np.round(C[:, 1].min(0), 3).tolist(), 'P5_max': np.round(C[:, 1].max(0), 3).tolist()} if C.shape[1] > 1 else {})), flush=True)
    for k in range(min(6, len(confs))):
        bf = bestfan(np.vstack([P, confs[k]]))
        print(json.dumps({name: k, 'extra': np.round(confs[k], 3).tolist(), 'best_fan': round(bf[0], 4), 'diam': round(bf[1], 4)}), flush=True)
