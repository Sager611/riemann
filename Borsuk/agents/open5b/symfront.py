"""symfront.py — driver: for each dmin, run symjoint from the best symscan grid points (aligned frame blocked, d >= dmin). NUMERICAL."""
import json, glob, subprocess, sys, os
here = os.path.dirname(os.path.abspath(__file__))
pts = []
for f in glob.glob(os.path.join(here, 'aws/sym_*.jsonl')):
    for l in open(f):
        x = json.loads(l)
        if x['+1+1'] >= 1 - 1e-6: pts.append(x)
for dm in map(float, sys.argv[1:]):
    cand = sorted([x for x in pts if x['d'] >= dm], key=lambda x: -x['r'])[:4]
    best = None
    for i, x in enumerate(cand):
        out = os.path.join(here, 'out/symj_d%.3f_%d.json' % (dm, i))
        res = subprocess.run([sys.executable, os.path.join(here, 'symjoint.py'), str(x['r']), str(x['a']), str(x['c']), str(dm), '48', str(i + 1), out], capture_output=True, text=True)
        line = [l for l in res.stdout.splitlines() if l.startswith('result')]
        if line and os.path.exists(out):
            D = json.load(open(out)); ok = D['info']['ineqmin_sym'] > -1e-7 and D['info']['eqv_sym'] < 1e-9 and D['info']['Mmin_eig'] > 0
            print(dm, i, 'start r', x['r'], 'd', x['d'], '->', round(D['r'], 6), 'd', round(D['info']['d'], 4), 'ok', ok, flush=True)
            if ok and (best is None or D['r'] > best[0]): best = (D['r'], out)
        else:
            print(dm, i, 'start r', x['r'], 'no result', res.stdout[-200:], res.stderr[-300:], flush=True)
    print('BEST', dm, best, flush=True)

