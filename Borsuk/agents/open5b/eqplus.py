"""eqplus.py — exact EQ+ certificate set at one S3 x S2-symmetric configuration from a symjoint solution (agent open5b):
exact configuration (theta rounded to 2^-40, c' solved exactly), the aligned-frame blocker from the solution, blockers for the other three
equivariant frames by multi-start at the exact configuration; four exact certificates via cert_sym.py. Usage: eqplus.py SYMJ.json OUTPREFIX NSTART"""
import sys, json, subprocess, os, numpy as np
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here)
from symscan import FR
from rotblock import tau, sample_omega
S = json.load(open(sys.argv[1])); outp = sys.argv[2]; ns = int(sys.argv[3])
th = S['info']['theta']; den = 2 ** 40
q = lambda v: str(Fr(round(v * den), den))
conf = outp + '_conf.json'
subprocess.run([sys.executable, os.path.join(here, 'symconf.py'), q(th[1]), q(th[3]), q(th[0] - th[2]), conf], check=True)
C = json.load(open(conf)); P = np.array(C['P']); r = C['r']
print('exact R', r, 'float r', S['r'], 'max |P - P_sol|', np.abs(P - np.array(S['P'])).max())
rng = np.random.default_rng(1); Z = sample_omega(rng, P, r, 40000)
sols = {'+1+1': {'b': S['b'], 'X': S['X'], 'tau': 1.0}}
for k in ('+1-1', '-1+1', '-1-1'):
    t, z = tau(P, FR[k], r, rng, ns, Z=Z)
    print(k, 'tau', t, flush=True)
    if t < 1 - 1e-9: raise SystemExit('frame %s not blocked at T = 1 (numerically)' % k)
    sols[k] = {'b': np.r_[0.0, z[:4]].tolist(), 'X': z[4:44].reshape(10, 4).tolist(), 'tau': t}
for k, v in sols.items():
    sf = '%s_sol_%s.json' % (outp, k)
    json.dump({'frame': k, 'tau': v['tau'], 'b': v['b'], 'X': v['X'], 'V': FR[k].tolist()}, open(sf, 'w'))
    subprocess.run([sys.executable, os.path.join(here, 'cert_sym.py'), conf, sf, '%s_cert_%s.json' % (outp, k)], check=True)

