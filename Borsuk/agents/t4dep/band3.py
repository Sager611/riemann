"""band3.py (agent t4dep): cover the canonical cone CONE_INDEX at r1 by certified contact-frame PD rules that are CONSTANT on each
cone-simplex (sites mode), recursive exact bisection of outer edges on failure, joint multiplier optimisation in t4pd (T4PD_JOINT).  Numerical rule optimization
(SLP), then the t4pd certificate (interval arithmetic, cone check T4PD_R1).
Usage: band3.py r1 CONE_INDEX OUTDIR MAXDEPTH T4PD [init (npy or jsonl with {ci})]"""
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
def certify(tag, svs, S):
    path = os.path.join(OUTD, tag + '.in'); write_t4pd(path, svs, S, list(range(5)))
    env = dict(os.environ, T4PD_R1=repr(r1), T4PD_JOINT=os.environ.get('T4PD_JOINT', '0.0625')); t0 = time.time()
    cdir = os.environ.get('T4PD_CERTDIR')
    if cdir: os.makedirs(cdir, exist_ok=True); env['T4PD_CERT'] = os.path.join(cdir, os.path.basename(OUTD.rstrip('/')) + '_' + tag + '.cert')
    p = subprocess.run([T4PD, path], capture_output=True, text=True, env=env)
    out = p.stdout; open(os.path.join(OUTD, tag + '.out'), 'w').write(out)
    return (bool(out.strip()) and out.strip().splitlines()[-1].startswith('ALL OK')), time.time() - t0
def polefan_sites(X0, R0, s):
    T = X0 / R0; V = np.array([np.r_[0, 0, 0, s]] + [np.r_[np.sqrt(15) / 4 * T[a], -s / 4] for a in range(4)])
    th = np.zeros((5, 5)); th[:, :4] = V; return sites_from_geom(th, X0)
def solve(tag, svs, depth, warm):
    """svs: 7 exact vertices (svs[0] = origin); children = halves at the exact midpoint of an outer edge (exact partition)."""
    cfgs = make_cfgs(svs); col = list(range(5))
    X0 = cfgs[1][0]; R0 = np.sqrt(cfgs[1][1]); t0 = time.time(); best = (9, None, None)
    inits = []
    if warm is not None: inits.append(warm)
    if INIT is not None: inits.append(INIT[:, :5].copy())
    if warm is None: inits += [t4_sites(X0, R0)]
    for S0 in inits:
        S2, val, vals = slp_multi(S0.copy(), col, cfgs, int(os.environ.get('B3_ITERS', '100')), log=False)
        S3 = dyadic(normalize(S2)); v3, vals3, _ = evaluate_multi(S3, col, cfgs, starts(48, 3))
        if v3 < best[0]: best = (v3, S3, vals3)
        if v3 < 0.9955: break
    val, S, vals = best
    rec = {'tag': tag, 'depth': depth, 'svs': [[float(x).hex() for x in s] for s in svs], 'num': val,
           'vals': list(map(float, vals)), 'opt_time': time.time() - t0, 'sites': S.tolist()}
    ok = False
    if val < float(os.environ.get('B3_CERTMAX', '0.9972')): ok, ct = certify(tag, svs, S); rec['cert'] = ok; rec['cert_time'] = ct
    rec['ok'] = ok; print(json.dumps({k: rec[k] for k in ('tag', 'depth', 'num', 'ok')}), flush=True)
    with open(os.path.join(OUTD, 'band_%d.jsonl' % ci), 'a') as f: f.write(json.dumps(rec) + '\n')
    if ok: return True
    if depth >= MAXD: return False
    bestE = (-1, 0, 0)
    for i in range(1, len(svs)):
        for j in range(i + 1, len(svs)): bestE = max(bestE, (np.linalg.norm(svs[i] - svs[j]), i, j))
    _, i, j = bestE; m = 0.5 * (svs[i] + svs[j])
    assert np.all(2 * m - svs[i] == svs[j])
    s1 = list(svs); s1[j] = m; s2 = list(svs); s2[i] = m
    a = solve(tag + 'a', s1, depth + 1, S); b = solve(tag + 'b', s2, depth + 1, S)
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
