"""cfgscan.py (agent t4dep): NUMERICAL scan of four-contact configurations at a fixed r for the best coloured power-diagram rule
value (min over rules of max cell diameter; cpdsearch multistart).  Looks for the configuration hardest for contact-dependent rules.
Usage: cfgscan.py TARGET_R NCONF SEED OUTPREFIX [NRUNS]   (writes OUTPREFIX.jsonl via cpdsearch.py, one config per call)"""
import sys, os, subprocess, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t4dlib import tet

TR = float(sys.argv[1]); N = int(sys.argv[2]); seed = int(sys.argv[3]); OUT = sys.argv[4]; NR = int(sys.argv[5]) if len(sys.argv) > 5 else 10
rng = np.random.default_rng(seed)


def r_of(s):
    try:
        X, r, lam = tet(1 - s)
    except np.linalg.LinAlgError:
        return None, None
    return r, lam


def at_r(sh):
    lo, hi = 0.0, 1.0 / max(sh)
    rl, _ = r_of(lo * sh)
    if rl is None or rl < TR: return None
    for _ in range(60):
        mid = 0.5 * (lo + hi); rm, lam = r_of(mid * sh)
        if rm is not None and rm > TR: lo = mid
        else: hi = mid
    s = lo * sh; r, lam = r_of(s)
    if r is None or abs(r - TR) > 1e-6 or not (lam > 1e-6).all(): return None
    return s


cfgs = []
fam = [np.array(v, float) for v in ([1, 1, 1, 1, 1, 1], [0, 0, 0, 0, 0, 1], [1, 0, 0, 0, 0, 1], [0, 1, 1, 1, 1, 0], [1, 1, 1, 0, 0, 0],
                                    [0, 0, 1, 0, 1, 1], [1, 1, 0, 1, 0, 0], [0, 0, 0, 1, 1, 1])]
for sh in fam:
    s = at_r(sh)
    if s is not None: cfgs.append(('fam', s))
while len(cfgs) < N:
    sh = rng.exponential(size=6) * (rng.random(6) < rng.uniform(0.3, 1.0))
    if sh.max() <= 0: continue
    s = at_r(sh)
    if s is not None: cfgs.append(('rand', s))
cfgs = cfgs[:N]
env = dict(os.environ, KLIST=os.environ.get('KLIST', '5,5,6'))
here = os.path.dirname(os.path.abspath(__file__))
for k, (kind, s) in enumerate(cfgs):
    q = ','.join('%.9f' % v for v in 1 - s)
    out = '%s_c%02d.jsonl' % (OUT, k)
    subprocess.run([sys.executable, os.path.join(here, 'cpdsearch.py'), q, str(NR), str(seed * 1000 + k), out, '80'], env=env,
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    best = None
    if os.path.exists(out):
        for line in open(out):
            try: d = json.loads(line)
            except Exception: continue
            if best is None or d['val'] < best: best = d['val']
    print(k, kind, 's', ' '.join('%.4f' % v for v in s), 'best', best, flush=True)
