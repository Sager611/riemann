#!/usr/bin/env python3
"""cex4 R5 scan: sampled beta_5 brackets of Omega_5(P) over five-contact configurations in R5 (r in (3/8, 0.384]).
Specs: FAM:r (nine unit edges + one short edge, squared circumradius r); EDGES:e1,...,e10 (IU order);
RAND:k:seed (k random near-extremal configurations); JSON:path (keys P or z[:20]).
Usage: r5_scan.py OUT.jsonl NRAY NSUP SEED SPEC [SPEC ...]"""
import sys, json, time, numpy as np
sys.path.insert(0, 'Borsuk/agents/cex4')
from r5lib import *
out, NRAY, NSUP, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
def configs(spec):
    t = spec.split(':')
    if t[0] == 'FAM':
        P, r, s = family_r(float(t[1])); yield spec, P, r
    elif t[0] == 'EDGES':
        e = [float(x) for x in t[1].split(',')]; P, r = embed(e); yield spec, P, r
    elif t[0] == 'JSON':
        J = json.load(open(t[1])); P = np.array(J['P']) if 'P' in J else np.array(J['z'][:20]).reshape(5, 4)
        r = float((P ** 2).sum(1).mean()); yield spec, P, r
    elif t[0] == 'RAND':
        k, sd = int(t[1]), int(t[2]); g = np.random.default_rng(sd); n = 0
        rlo, rhi = (float(t[3]), float(t[4])) if len(t) > 4 else (0.375, 0.384)
        while n < k:
            e = list(np.minimum(1.0, 1.0 - np.abs(g.normal(0, 0.12 if rhi > 0.378 else 0.4, 10)) * (g.uniform(size=10) < (0.35 if rhi > 0.378 else 0.2))))
            P, r = embed(e)
            if P is None or not (max(0.375, rlo) < r <= min(0.384, rhi)) or not admissible(P, r): continue
            n += 1; yield 'RAND:%d:%d#%d' % (k, sd, n), P, r
for spec in sys.argv[5:]:
    for name, P, r in configs(spec):
        if P is None or not admissible(P, r):
            print(json.dumps({'spec': name, 'error': 'inadmissible'})); continue
        t0 = time.time(); S = sample(P, r, NRAY, NSUP, rng)
        a, b, X = bracket(S, rng)
        E = sorted(round(float(np.linalg.norm(P[i] - P[j])), 4) for i, j in IU)
        rec = {'spec': name, 'r': round(r, 6), 'lam': sorted(round(float(l), 4) for l in weights(P)), 'edges': E, 'n': len(S), 'unsat_at': round(a, 4), 'col_at': None if b is None else round(b, 4), 'sec': round(time.time() - t0, 1), 'P': P.tolist()}
        print(json.dumps({k: v for k, v in rec.items() if k != 'P'}), flush=True)
        with open(out, 'a') as f: f.write(json.dumps(rec) + '\n')
