# P14 prototype: rigorous zone enclosure (Borsuk/code/p14_zone.c, exact integer B&B) for fans optimised on samples of H(u),
# then the region-pair CSP (box-box min distances, exact) solved by kissat.  Prints zone sizes per fan and the CSP result.
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, json, subprocess, time, os
sys.path.insert(0, 'Borsuk/code')
from p6_pd import body, interior
from p6_survey import boundary, d2
from p6_cones import rot, SIMP
u = json.loads(sys.argv[1]); nfan, seed, lg, D = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
maxout = int(sys.argv[6]) if len(sys.argv) > 6 else 200000
rng = np.random.default_rng(seed); rho, P, cuts = body({'u': u}); S = 1 << D
Smp = np.concatenate([boundary(rho, P, cuts, 4000, rng), interior(rho, P, cuts, 800, rng)]); n = len(Smp)
DD = np.empty((n, n), np.float32)
for i0 in range(0, n, 500): DD[i0:i0 + 500] = d2(Smp[i0:i0 + 500], Smp)
def phi(z):
    l = np.argmax((Smp - z[6:]) @ (SIMP @ rot(z[:6]).T).T, 1); m = 0.0
    for j in range(5):
        idx = np.flatnonzero(l == j)
        if len(idx) > 1: m = max(m, float(DD[np.ix_(idx, idx)].max()))
    return np.sqrt(m)
fans = []
for k in range(nfan):
    z = np.r_[rng.uniform(-np.pi, np.pi, 6), np.zeros(4)]; f = phi(z); sig = np.r_[np.full(6, 0.3), np.full(4, 0.03)]
    for it in range(250):
        Z = z[None] + sig[None] * rng.normal(size=(8, 10)); fs = [phi(q) for q in Z]; o = int(np.argmin(fs))
        if fs[o] < f: z, f = Z[o], fs[o]
        else: sig *= 0.93
        if sig[0] < 1e-3: break
    fans.append((f, z))
del DD
# exact enclosure input: Omega ⊇ H(u): R2 >= rho S^2, centres rounded, radius^2 >= (1 + 2/S)^2 S^2
R2 = int(np.ceil(rho * S * S * (1 + 1e-12))) + 4
Pi = [[int(round(c * S)) for c in p] for p in P]; r2 = int(np.ceil((1 + 4.0 / S) ** 2 * S * S)) + 4
hdr = '%d %d\n%d\n' % (D, R2, len(Pi)) + ''.join(' '.join(map(str, p)) + ' %d\n' % r2 for p in Pi) + '%d\n' % (S // 2)
zones = []; t0 = time.time()
for k, (f, z) in enumerate(fans):
    c = [int(round(x * S)) for x in z[6:]]; E = (SIMP @ rot(z[:6]).T) * S
    inp = hdr + ' '.join(map(str, c)) + '\n' + ''.join(' '.join(str(int(round(x))) for x in e) + '\n' for e in E) + '%d %d\n' % (lg, maxout)
    r = subprocess.run([(_paths_os.environ.get('RIEMANN_PATH_D1ECD4D94A', 'input-d1ecd4d94a'))], input=inp, capture_output=True, text=True)
    boxes = np.array([[int(t) for t in l.split()] for l in r.stdout.splitlines() if l and not l.startswith('#')], dtype=np.int64).reshape(-1, 16)
    zones.append(boxes); print(json.dumps({'fan': k, 'sampled_max_piece': round(f, 4), 'zone_box_pairs': len(boxes), 'sec': round(time.time() - t0)}), flush=True)
# CSP
def mind2(A0, A1, B0, B1):   # arrays (n,4),(n,4),(m,4),(m,4) -> (n,m) exact via int64 (D <= 30 keeps squares < 2^63)
    g = np.maximum(0, np.maximum(A0[:, None, :] - B1[None, :, :], B0[None, :, :] - A1[:, None, :])).astype(np.float64)
    return (g * g).sum(-1)
if any(len(zb) == 0 for zb in zones): print(json.dumps({'CSP': 'some fan has an empty zone: that fan splits every X (certified)'})); sys.exit()
lim = float(S) * S; fn = (_paths_os.path.join(_paths_tmp(), 'p14csp_%d.cnf')) % os.getpid(); off = np.cumsum([0] + [len(zb) for zb in zones]); ncl = 0
with open(fn, 'w') as fh:
    fh.write('p cnf %d 0\n' % off[-1])
    for i, zb in enumerate(zones): fh.write(' '.join(str(off[i] + p + 1) for p in range(len(zb))) + ' 0\n'); ncl += 1
    for i in range(len(zones)):
        Ai = zones[i]
        for l in range(i + 1, len(zones)):
            Bl = zones[l]; bad = np.zeros((len(Ai), len(Bl)), bool)
            for s in range(2):
                for t in range(2):
                    bad |= mind2(Ai[:, 8 * s:8 * s + 8:2], Ai[:, 8 * s + 1:8 * s + 8:2], Bl[:, 8 * t:8 * t + 8:2], Bl[:, 8 * t + 1:8 * t + 8:2]) > lim
            a, b = np.nonzero(bad)
            if len(a): np.savetxt(fh, np.c_[-(off[i] + a + 1), -(off[l] + b + 1), np.zeros(len(a), int)], fmt='%d'); ncl += len(a)
with open(fn) as fh: body_ = fh.read().split('\n', 1)[1]
with open(fn, 'w') as fh: fh.write('p cnf %d %d\n' % (off[-1], ncl)); fh.write(body_)
r = subprocess.run([(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')), '-q', fn], capture_output=True, text=True)
print(json.dumps({'CSP_vars': int(off[-1]), 'clauses': ncl, 'kissat': {10: 'SAT', 20: 'UNSAT'}.get(r.returncode, r.returncode), 'sec': round(time.time() - t0)}), flush=True)
os.remove(fn)
