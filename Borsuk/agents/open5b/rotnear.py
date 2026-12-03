"""rotnear.py — tau(Q U, p) for rotations Q = expm(eps A) near the aligned frame (A random skew, |A|_F = 1). NUMERICAL.
Usage: rotnear.py SOL.json NDIR NSTART SEED OUT.jsonl eps [eps ...]"""
import sys, json, time, numpy as np
from scipy.linalg import expm
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import U
from rotblock import tau, sample_omega, load_conf
P, r = load_conf(sys.argv[1]); nd, ns, seed, out = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
eps = [float(e) for e in sys.argv[6:]]
rng = np.random.default_rng(seed); Z = sample_omega(rng, P, r, 40000); t0 = time.time(); f = open(out, 'w')
for e in eps:
    for k in range(nd):
        A = rng.normal(size=(4, 4)); A = A - A.T; A /= np.linalg.norm(A)
        Q = expm(e * A); V = U @ Q.T
        tv, z = tau(P, V, r, rng, ns, Z=Z)
        f.write(json.dumps({'eps': e, 'k': k, 'tau': round(tv, 6), 'A': A.round(8).tolist(), 'sec': round(time.time() - t0, 1)}) + '\n'); f.flush()
f.close()

