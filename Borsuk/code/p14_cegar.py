# Fan CEGAR (sampled, with fuzz): fans F_1..F_m; adversary = point-level CSP (kissat): choose sample points U (pairwise
# distances <= kthr) containing, for every fan, a same-cone pair at distance >= cthr.  If SAT, add a new fan optimised on the
# sample with a penalty for not splitting the adversary's points; repeat until UNSAT (every X with diam <= 1 split by a fan).
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, json, time, subprocess, os
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
specarg, seed, cthr, kthr, maxfans, nb = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
spec = json.loads(open(specarg).read()) if specarg.endswith('.json') else json.loads(specarg)
rng = np.random.default_rng(seed); rho, P, cuts = body(spec)
S = np.concatenate([boundary(rho, P, cuts, nb, rng), interior(rho, P, cuts, nb // 5, rng)]); n = len(S)
D = np.empty((n, n), np.float32)
for i0 in range(0, n, 500): D[i0:i0 + 500] = d2(S[i0:i0 + 500], S)
c2, k2 = cthr * cthr, kthr * kthr
def labels(z, Y=None): Y = S if Y is None else Y; return np.argmax((Y - z[6:]) @ (SIMP @ rot(z[:6]).T).T, 1)
def phi(z, Xp=None):
    l = labels(z); m = 0.0
    for j in range(5):
        idx = np.flatnonzero(l == j)
        if len(idx) > 1: m = max(m, float(D[np.ix_(idx, idx)].max()))
    pen = 0.0
    if Xp is not None and len(Xp):
        lx = labels(z, S[Xp]); DX = D[np.ix_(Xp, Xp)]
        same = (lx[:, None] == lx[None, :]) & (DX >= c2); pen = 1.0 * same.sum()
    return np.sqrt(m) + pen
def optfan(Xp=None, starts=3):
    best = (9e9, None)
    for s in range(starts):
        z = np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]; f = phi(z, Xp); sig = np.r_[np.full(6, 0.3), np.full(4, 0.03)]
        for it in range(200):
            Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q, Xp) for q in Z]; o = int(np.argmin(fs))
            if fs[o] < f: z, f = Z[o], fs[o]
            else: sig *= 0.93
            if sig[0] < 1e-3: break
        if f < best[0]: best = (f, z)
    return best[1]
def crit_pairs(z):
    l = labels(z); out = []
    for j in range(5):
        idx = np.flatnonzero(l == j); sub = D[np.ix_(idx, idx)]; a, b = np.nonzero(np.triu(sub >= c2, 1)); out.append(np.c_[idx[a], idx[b]])
    return np.concatenate(out)
fans = [optfan() for _ in range(4)]; t0 = time.time()
while True:
    CP = [crit_pairs(z) for z in fans]
    if any(len(c) == 0 for c in CP): print(json.dumps({'result': 'a fan with no critical pair: certificate trivial', 'fans': len(fans)})); break
    V = np.unique(np.concatenate([c.ravel() for c in CP])); vid = -np.ones(n, np.int64); vid[V] = np.arange(len(V)); nV = len(V)
    fn = (_paths_os.path.join(_paths_tmp(), 'fcg_%d.cnf')) % os.getpid(); ncl = 0; nvar = nV
    with open(fn, 'w') as fh:
        fh.write('p cnf 0 0\n')
        sub = D[np.ix_(V, V)]; a, b = np.nonzero(np.triu(sub > k2, 1))
        if len(a): np.savetxt(fh, np.c_[-(a + 1), -(b + 1), np.zeros(len(a), int)], fmt='%d'); ncl += len(a)
        del sub
        for c in CP:
            t = nvar + 1 + np.arange(len(c)); nvar += len(c)
            fh.write(' '.join(map(str, t)) + ' 0\n'); ncl += 1
            np.savetxt(fh, np.c_[-t, vid[c[:, 0]] + 1, np.zeros(len(c), int)], fmt='%d'); np.savetxt(fh, np.c_[-t, vid[c[:, 1]] + 1, np.zeros(len(c), int)], fmt='%d'); ncl += 2 * len(c)
    with open(fn) as fh: fh.readline(); rest = fh.read()
    with open(fn, 'w') as fh: fh.write('p cnf %d %d\n' % (nvar, ncl)); fh.write(rest)
    del rest
    r = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True, timeout=3600)
    os.path.exists(fn) and os.remove(fn)
    if r.returncode == 20:
        print(json.dumps({'result': 'UNSAT', 'fans': len(fans), 'critical_points': nV, 'clauses': ncl, 'sec': round(time.time() - t0)}), flush=True); break
    if r.returncode != 10: print(json.dumps({'result': 'solver', 'rc': r.returncode})); break
    lits = [int(x) for l in r.stdout.splitlines() if l.startswith('v') for x in l[1:].split()]
    Xp = V[[x - 1 for x in lits if 0 < x <= nV]]
    print(json.dumps({'fans': len(fans), 'adversary_points': len(Xp), 'critical_points': nV, 'clauses': ncl, 'sec': round(time.time() - t0)}), flush=True)
    np.save((_paths_os.environ.get('RIEMANN_PATH_95AD0CBE42', 'input-95ad0cbe42-%d-%d')) % (seed, len(fans)), S[Xp])
    if len(fans) >= maxfans: print(json.dumps({'result': 'fan budget exhausted'})); break
    fans.append(optfan(Xp))
np.save((_paths_os.environ.get('RIEMANN_PATH_E329A2100B', 'input-e329a2100b-%d')) % seed, np.array(fans))
