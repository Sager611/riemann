"""band.py (agent t4dep): cover the canonical cone of one ordering (cones.py) at r1 by certified contact-frame PD rules; recursive
bisection of the face simplex on failure.  Steps per (sub)cone: rule optimization over its vertices (ruleopt-style SLP, numerical),
then t4pd certificate (interval arithmetic) with T4PD_R1 cone check.  Usage: band.py r1 CONE_INDEX OUTDIR [maxdepth] [T4PD binary]"""
import os as _paths_os
import sys, os, json, time, subprocess, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from pdcf import *
from t4dlib import tet
r1 = float(sys.argv[1]); ci = int(sys.argv[2]); OUTD = sys.argv[3]; MAXD = int(sys.argv[4]) if len(sys.argv) > 4 else 3
T4PD = sys.argv[5] if len(sys.argv) > 5 else (_paths_os.environ.get('RIEMANN_PATH_75243B8C56', 'input-75243b8c56'))
os.makedirs(OUTD, exist_ok=True); rng = np.random.default_rng(1000 + ci)
IDX = {'01': 0, '02': 1, '03': 2, '12': 3, '13': 4, '23': 5}
def F4(s): return tet(1 - np.asarray(s))[1]
def rho_vertex(f):
    lo, hi = 0.0, 1.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if F4(mid * f) >= r1: lo = mid
        else: hi = mid
    v = np.ceil(hi * (1 + 1e-9) * f * 2.0 ** 40) / 2.0 ** 40; assert F4(v) <= r1; return v
def init_rule(kind, X0, R0):
    th = np.zeros((5, 5))
    if kind == 't4':
        C = rng.uniform(-0.26, -0.18); lam = rng.uniform(2, 6); th[0] = [0, 0, 0, -lam, lam * C]
        for i in range(4): th[1 + i, :3] = X0[i] / R0
        th[:, :4] += 0.05 * rng.normal(size=(5, 4))
    else:
        s = rng.choice([-1, 1]); T = X0 / R0; V = np.array([np.r_[0, 0, 0, s]] + [np.r_[np.sqrt(15) / 4 * T[a], -s / 4] for a in range(4)])
        th[:, :4] = V; th[:, 4] = 0.05 * rng.normal(size=5)
    return sites_from_geom(th, X0)
def optimize(svs, inits, iters=150):
    cfgs = make_cfgs(svs); best = (9, None)
    for S0 in inits:
        S2, val, vals = slp_multi(S0, list(range(5)), cfgs, iters, log=False)
        S3 = dyadic(normalize(S2)); v3, vals3, _ = evaluate_multi(S3, list(range(5)), cfgs, starts(48, 3))
        if v3 < best[0]: best = (v3, S3, vals3)
    return best
def certify(tag, svs, S):
    path = os.path.join(OUTD, tag + '.in'); write_t4pd(path, svs, S, list(range(5)))
    env = dict(os.environ, T4PD_R1=repr(r1)); t0 = time.time()
    p = subprocess.run([T4PD, path], capture_output=True, text=True, env=env)
    out = p.stdout; open(os.path.join(OUTD, tag + '.out'), 'w').write(out)
    return ('ALL OK' in out.splitlines()[-1] if out.strip() else False), time.time() - t0
def solve(tag, fs, depth, parentS):
    svs = [np.zeros(6)] + [rho_vertex(f) for f in fs]
    X0 = tet(1 - svs[1])[0]; R0 = np.sqrt(F4(svs[1]))
    inits = ([parentS] if parentS is not None else []) + [init_rule(k, X0, R0) for k in ('t4', 'polefan', 't4')]
    t0 = time.time(); val, S, vals = optimize(svs, inits)
    rec = {'tag': tag, 'depth': depth, 'fs': [list(map(float, f)) for f in fs], 'svs': [list(map(float, s)) for s in svs], 'num': val,
           'vals': list(map(float, vals)), 'opt_time': time.time() - t0, 'sites': S.tolist()}
    ok = False
    if val < 0.9985:
        ok, ct = certify(tag, svs, S); rec['cert'] = ok; rec['cert_time'] = ct
    rec['ok'] = ok; print(json.dumps({k: rec[k] for k in ('tag', 'depth', 'num', 'ok')}), flush=True)
    with open(os.path.join(OUTD, 'band_%d.jsonl' % ci), 'a') as f: f.write(json.dumps(rec) + '\n')
    if ok: return True
    if depth >= MAXD: return False
    # bisect the longest edge of the face simplex
    best = (-1, 0, 0)
    for i in range(len(fs)):
        for j in range(i + 1, len(fs)):
            d = np.linalg.norm(fs[i] - fs[j]); best = max(best, (d, i, j))
    _, i, j = best; m = 0.5 * (fs[i] + fs[j])
    f1 = list(fs); f1[j] = m; f2 = list(fs); f2[i] = m
    a = solve(tag + 'a', f1, depth + 1, S); b = solve(tag + 'b', f2, depth + 1, S)
    return a and b
import itertools
others = ['01', '02', '03', '12', '13']; perms = []
for perm in itertools.permutations(others):
    side = [e for e in perm if e in ('02', '03', '12', '13')]
    if side[-1] == '02': perms.append(perm)
perm = perms[ci]; fs = [np.eye(6)[IDX['23']]]; acc = np.eye(6)[IDX['23']].copy()
for i, e in enumerate(reversed(perm)): acc = acc + np.eye(6)[IDX[e]]; fs.append(acc / (i + 2))
res = solve('c%02d' % ci, fs, 0, None)
print('CONE', ci, 'DONE', res, flush=True)
