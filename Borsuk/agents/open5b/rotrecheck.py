"""rotrecheck.py — recheck rotations with tau < 1 from rotblock/rotnear outputs with many more starts. NUMERICAL.
Usage: rotrecheck.py CONF.json IN.jsonl NSTART SEED OUT.jsonl"""
import sys, json, numpy as np
from scipy.linalg import expm
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import U
from rotblock import tau, sample_omega
C = json.load(open(sys.argv[1])); P = np.array(C['P']); r = C['r']; ns, seed, out = int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
rng = np.random.default_rng(seed); Z = sample_omega(rng, P, r, 40000); f = open(out, 'w')
for l in open(sys.argv[2]):
    x = json.loads(l)
    if 'tau' not in x or x['tau'] >= 1 - 1e-6 or ('Q' not in x and 'A' not in x): continue
    Q = np.array(x['Q']) if 'Q' in x else expm(x['eps'] * np.array(x['A']))
    t, _ = tau(P, U @ Q.T, r, rng, ns, Z=Z)
    f.write(json.dumps({'tau_old': x['tau'], 'tau_new': round(t, 6), 'eps': x.get('eps'), 'k': x.get('k')}) + '\n'); f.flush()
f.close()

