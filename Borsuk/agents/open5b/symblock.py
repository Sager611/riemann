"""symblock.py — KKM blockers (T = 1, gap gamma) for the four S3 x S2-equivariant regular frames at one exact symmetric configuration.
NUMERICAL search; saves one solution per frame (b, X in R^4 coordinates, unit frame). Usage: symblock.py CONF.json NSTART SEED OUTPREFIX [GAMMA]"""
import sys, json, numpy as np
sys.path.insert(0, __import__('os').path.dirname(__file__))
from symscan import FR
from rotblock import tau, sample_omega
C = json.load(open(sys.argv[1])); P = np.array(C['P']); r = C['r']; ns, seed, outp = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
gam = float(sys.argv[5]) if len(sys.argv) > 5 else 2e-4
rng = np.random.default_rng(seed); Z = sample_omega(rng, P, r, 40000)
for k, V in FR.items():
    t, z = tau(P, V, r, rng, ns, gam=gam, Z=Z)
    print(k, t, flush=True)
    if z is not None:
        json.dump({'conf': sys.argv[1], 'frame': k, 'tau': t, 'gamma': gam, 'b': np.r_[0.0, z[:4]].tolist(), 'X': z[4:44].reshape(10, 4).tolist(), 'V': V.tolist()},
                  open('%s_%s.json' % (outp, k), 'w'))

