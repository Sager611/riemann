"""band2.py (agent t4dep): cover the canonical cone CONE_INDEX at r1 by certified contact-frame PD rules with per-vertex (beta, b)
(affine in s on each cone-simplex; ENGINE.md), recursive bisection of the face simplex on failure.  Numerical rule optimization
(SLP), then the t4pd certificate (interval arithmetic, cone check T4PD_R1).
Usage: band2.py r1 CONE_INDEX OUTDIR MAXDEPTH T4PD [init_sites.npy]"""
import sys, os, json, time, subprocess, itertools, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from pdcf import *
from t4dlib import tet
r1 = float(sys.argv[1]); ci = int(sys.argv[2]); OUTD = sys.argv[3]; MAXD = int(sys.argv[4]); T4PD = sys.argv[5]
INIT = None
if len(sys.argv) > 6:
    pth = sys.argv[6].replace('{ci}', str(int(sys.argv[2])))
    if pth.endswith('.jsonl'):
        try:
            recs = [json.loads(l) for l in open(pth)]; rr = [d for d in recs if d.get('ok')] or recs
            if 'sites' in rr[0]: INIT = np.array(rr[0]['sites'])
            else: INIT = np.c_[np.array(rr[0]['Sc']), np.array(rr[0]['Bv'])[1]]
        except Exception as e: print('no init', e)
    else: INIT = np.load(pth)[:, :5]
os.makedirs(OUTD, exist_ok=True); rng = np.random.default_rng(2000 + ci)
IDX = {'01': 0, '02': 1, '03': 2, '12': 3, '13': 4, '23': 5}
def F4(s): return tet(1 - np.asarray(s))[1]
def rho_vertex(f):
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if F4(mid * f) >= r1: lo = mid
        else: hi = mid
    v = np.ceil(hi * (1 + 1e-9) * f * 2.0 ** 40) / 2.0 ** 40; assert F4(v) <= r1; return v
def t4_sites(X0, R0, C=-0.22, lam=4.0):
    th = np.zeros((5, 5)); th[0] = [0, 0, 0, -lam, lam * C]
    for i in range(4): th[1 + i, :3] = X0[i] / R0
    return sites_from_geom(th, X0)
def certify(tag, svs, Sc, Bv):
    path = os.path.join(OUTD, tag + '.in'); write_t4pd_v(path, svs, Sc, Bv, list(range(5)))
    env = dict(os.environ, T4PD_R1=repr(r1)); t0 = time.time()
    cdir = os.environ.get('T4PD_CERTDIR')
    if cdir: os.makedirs(cdir, exist_ok=True); env['T4PD_CERT'] = os.path.join(cdir, os.path.basename(OUTD.rstrip('/')) + '_' + tag + '.cert')
    p = subprocess.run([T4PD, path], capture_output=True, text=True, env=env)
    out = p.stdout; open(os.path.join(OUTD, tag + '.out'), 'w').write(out)
    return (bool(out.strip()) and out.strip().splitlines()[-1].startswith('ALL OK')), time.time() - t0
def solve(tag, svs, depth, warm):
    """svs: 7 exact vertices (svs[0] = origin); children of a bisection are the two halves of the simplex (exact midpoint of an
    outer edge), so they partition their parent exactly and inherit its cover property."""
    cfgs = make_cfgs(svs); col = list(range(5))
    X0 = cfgs[1][0]; R0 = np.sqrt(cfgs[1][1]); t0 = time.time(); best = (9, None, None)
    inits = []
    if warm is not None: inits.append(warm)
    if INIT is not None: inits.append((INIT[:, :3].copy(), np.repeat(INIT[None, :, 3:5], len(svs), axis=0)))
    S = t4_sites(X0, R0); inits.append((S[:, :3].copy(), np.repeat(S[None, :, 3:5], len(svs), axis=0)))
    for (Sc, Bv) in inits:
        Sc2, Bv2, val, vals = slp_multi_v(Sc.copy(), Bv.copy(), col, cfgs, 200, log=False)
        Sc3, Bv3 = normalize_v(Sc2, Bv2); Sc3 = dyadic(Sc3); Bv3 = dyadic(Bv3)
        v3, vals3, _ = evaluate_multi_v(Sc3, Bv3, col, cfgs, starts(48, 3))
        if v3 < best[0]: best = (v3, (Sc3, Bv3), vals3)
        if v3 < 0.996: break
    val, (Sc, Bv), vals = best
    rec = {'tag': tag, 'depth': depth, 'svs': [[float(x).hex() for x in s] for s in svs], 'num': val,
           'vals': list(map(float, vals)), 'opt_time': time.time() - t0, 'Sc': Sc.tolist(), 'Bv': Bv.tolist()}
    ok = False
    if val < 0.9985: ok, ct = certify(tag, svs, Sc, Bv); rec['cert'] = ok; rec['cert_time'] = ct
    rec['ok'] = ok; print(json.dumps({k: rec[k] for k in ('tag', 'depth', 'num', 'ok')}), flush=True)
    with open(os.path.join(OUTD, 'band_%d.jsonl' % ci), 'a') as f: f.write(json.dumps(rec) + '\n')
    if ok: return True
    if depth >= MAXD: return False
    # bisect the longest outer edge (vertices 1..6) at its exact midpoint
    bestE = (-1, 0, 0)
    for i in range(1, len(svs)):
        for j in range(i + 1, len(svs)): bestE = max(bestE, (np.linalg.norm(svs[i] - svs[j]), i, j))
    _, i, j = bestE; m = 0.5 * (svs[i] + svs[j]); Bm = 0.5 * (Bv[i] + Bv[j])
    assert np.all(2 * m - svs[i] == svs[j])   # exact midpoint (dyadic data)
    s1 = list(svs); s1[j] = m; B1 = Bv.copy(); B1[j] = Bm
    s2 = list(svs); s2[i] = m; B2 = Bv.copy(); B2[i] = Bm
    a = solve(tag + 'a', s1, depth + 1, (Sc, B1)); b = solve(tag + 'b', s2, depth + 1, (Sc, B2))
    return a and b
others = ['01', '02', '03', '12', '13']; perms = []
for perm in itertools.permutations(others):
    side = [e for e in perm if e in ('02', '03', '12', '13')]
    if side[-1] == '02': perms.append(perm)
perm = perms[ci]; fs = [np.eye(6)[IDX['23']]]; acc = np.eye(6)[IDX['23']].copy()
for i, e in enumerate(reversed(perm)): acc = acc + np.eye(6)[IDX[e]]; fs.append(acc / (i + 2))
svs0 = [np.zeros(6)] + [rho_vertex(f) for f in fs]
res = solve('c%02d' % ci, svs0, 0, None)
print('CONE', ci, 'DONE', res, flush=True)
