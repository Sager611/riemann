#!/usr/bin/env python3
"""D15 lenses: icosian quasicrystal pool (window R, Rs) at squared distance s = (p + q phi)/16.  (1) whole-pool
5-colouring by kissat; (2) else H4-reduced lenses (x0 over H4-orbit representatives of the pool, y over Stab(x0)-orbit
representatives of its s-neighbours; the pool is checked invariant under all 14,400 elements) with bnb_colour.py.
Usage: ico_bnb.py R Rs p q OUT"""
import sys, json, os, subprocess, tempfile, numpy as np
sys.path.insert(0, 'Borsuk/code')
import d1
R, Rs, p0, q0, out = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
d1.set_field('Q5'); roots = d1.icosians()
RA = np.array([[int(4 * u.a) for u in r] for r in roots], np.int64); RB = np.array([[int(4 * u.b) for u in r] for r in roots], np.int64)
PHI = (1 + np.sqrt(5.0)) / 2; PHIC = (1 - np.sqrt(5.0)) / 2   # d1's Q5 generator w = phi (w^2 = w + 1)
pts = {(0,) * 8}; frontier = [(np.zeros(4, np.int64), np.zeros(4, np.int64))]
while frontier:
    nf = []
    for A, B in frontier:
        for k in range(120):
            A2, B2 = A + RA[k], B + RB[k]; key = tuple(A2.tolist() + B2.tolist())
            if key in pts: continue
            x = (A2 + B2 * PHI) / 4; xs = (A2 + B2 * PHIC) / 4
            if x @ x <= R * R + 1e-9 and xs @ xs <= Rs * Rs + 1e-9: pts.add(key); nf.append((A2, B2))
    frontier = nf
P = np.array(sorted(pts), np.int64); A_, B_ = P[:, :4], P[:, 4:]; X = (A_ + B_ * PHI) / 4; n = len(X)
def epair(i):
    dA = A_ - A_[i]; dB = B_ - B_[i]; return (dA * dA + dB * dB).sum(1), (2 * dA * dB + dB * dB).sum(1)
nb = []
for i in range(n):
    pp, qq = epair(i); nb.append(np.flatnonzero((pp == p0) & (qq == q0)))
U = np.array([i for i in range(n) for j in nb[i] if j > i], np.int32); V = np.array([j for i in range(n) for j in nb[i] if j > i], np.int32)
s = float((p0 + q0 * PHI) / 16); rec = {'R': R, 'Rs': Rs, 's': [p0, q0], 'n': n, 'edges': int(len(U))}
fd, fn = tempfile.mkstemp(suffix='.cnf'); os.close(fd); K = 5
with open(fn, 'w') as f:
    f.write('p cnf %d %d\n' % (n * K, n + len(U) * K))
    for v in range(n): f.write(' '.join(str(v * K + c + 1) for c in range(K)) + ' 0\n')
    for a, b in zip(U.tolist(), V.tolist()):
        for c in range(K): f.write('-%d -%d 0\n' % (a * K + c + 1, b * K + c + 1))
r = subprocess.run(['bash', '.scratch/memcap.sh', '200', '300', 'Borsuk/.scratch/tools/kissat/build/kissat', '-q', fn], capture_output=True, text=True); os.remove(fn)
if r.returncode == 10:
    col = np.full(n, -1)
    for L in (int(x) for l in r.stdout.split('\n') if l.startswith('v') for x in l.split()[1:]):
        if L > 0: col[(L - 1) // K] = (L - 1) % K
    assert (col >= 0).all() and not np.any(col[U] == col[V]); rec['result'] = 'COLOURED'
    with open(out, 'a') as f: f.write(json.dumps(rec) + '\n')
    print(json.dumps(rec)); sys.exit()
rec['whole'] = {20: 'UNSAT'}.get(r.returncode, 'TIME'); print('stage: whole done', rec['whole'], r.stderr[-120:], file=sys.stderr, flush=True)
GR = np.load('Borsuk/.scratch/h4_group.npy')
# vectorised exact matching (no Python tuples: object churn grew the driver past the memory cap)
def keys(Y): return np.ascontiguousarray(np.round(Y * 1e6).astype(np.int64)).view(np.dtype((np.void, 32))).ravel()
KX = keys(X); order = np.argsort(KX); KS = KX[order]
def perm_of(g):
    ky = keys(X @ g.T); pos = np.searchsorted(KS, ky); pos = np.minimum(pos, n - 1)
    assert np.all(KS[pos] == ky), 'pool not invariant'
    return order[pos].astype(np.int32)
for g in GR: perm_of(g)
print('stage: invariance ok', file=sys.stderr, flush=True)
seen = set(); res = []
for x0 in range(n):
    if x0 in seen or len(nb[x0]) == 0: continue
    imgs = X[x0] @ GR.transpose(0, 2, 1); ko = keys(imgs); po = order[np.minimum(np.searchsorted(KS, ko), n - 1)]; seen |= set(po.tolist())
    st = np.array([perm_of(g) for g in GR[np.abs(imgs - X[x0]).max(1) < 1e-6]], np.int32)
    cov = set()
    for y in nb[x0].tolist():
        if y in cov: continue
        cov |= set(st[:, y].tolist())
        dx = np.sqrt(((X - X[x0]) ** 2).sum(1)); dy = np.sqrt(((X - X[y]) ** 2).sum(1))
        L = np.flatnonzero((dx ** 2 <= s + 1e-7) & (dy ** 2 <= s + 1e-7)); Ll = L.tolist()
        f2 = 'Borsuk/.scratch/icol_%d_%d.npy' % (x0, y); np.save(f2, X[L]); print('stage: lens', x0, y, len(L), file=sys.stderr, flush=True)
        pr = subprocess.run(['bash', '.scratch/memcap.sh', '250', '40000', 'uv', 'run', '--no-project', '--with', 'numpy', 'python', 'Borsuk/code/bnb_colour.py', f2, repr(s), '5', '%d,%d' % (Ll.index(x0), Ll.index(y)), '36000', 'Borsuk/.scratch/bnb.jsonl', 'ico_%s_%s_%d_%d_%d_%d' % (R, Rs, p0, q0, x0, y)], capture_output=True, text=True)
        rr = next((json.loads(l) for l in pr.stdout.split('\n') if l.startswith('{')), {'result': 'ERR'}); os.remove(f2); res.append(rr['result'])
        if rr['result'] == 'ERR': print('ERR', x0, y, pr.stderr[-600:], file=sys.stderr)
        if rr['result'] == 'FOUND': break
rec['lenses'] = len(res); rec['result'] = 'NONE' if all(x == 'NONE' for x in res) else '/'.join(sorted(set(res)))
with open(out, 'a') as f: f.write(json.dumps(rec) + '\n')
print(json.dumps(rec))
