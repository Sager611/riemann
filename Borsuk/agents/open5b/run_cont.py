"""run_cont.py — continuation: from an exact open5 D5 certificate (H coordinates), maximise r at T = 1 with d >= dmin. NUMERICAL.
Usage: run_cont.py CERT OUTPREFIX GAMMA DMIN [DMIN ...]"""
import sys, json, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import *

def from_d5cert(path):
    D = json.load(open(path))
    f = lambda L: np.array([[float(Fr(t)) for t in p] for p in L])
    P5, X5, Y5 = f(D['contacts5']), f(D['x']), f(D['y']); b5 = np.array([float(Fr(t)) for t in D['b']])
    P = P5 @ BH; X = np.vstack([X5, Y5]) @ BH; b = b5 / np.sqrt(0.8)
    return P, X, b, float(Fr(D['R']))

def jac_test(pr, z, h=1e-6):
    for fn, jf in ((pr.eq, pr.eq_jac), (pr.ineq, pr.ineq_jac)):
        J = jf(z); Jn = np.zeros_like(J)
        for k in range(NV):
            e = np.zeros(NV); e[k] = h; Jn[:, k] = (fn(z + e) - fn(z - e)) / (2 * h)
        print('jac err', np.abs(J - Jn).max())

if __name__ == '__main__':
    src = sys.argv[1]; outp = sys.argv[2]; gam = float(sys.argv[3])
    P, X, b, r = from_d5cert(src)
    for dm in map(float, sys.argv[4:]):
        pr = Prob('maxr', 1.0, gamma=gam, dmin=dm)
        z0 = start_from(P, X, b, r, 1.0)
        if dm == float(sys.argv[4]): print('start', pr.check(z0)); jac_test(pr, z0)
        z, info = pr.solve(z0, maxiter=2000)
        print('dmin', dm, 'result', {k: round(v, 6) for k, v in info.items()}, flush=True)
        dump(z, info, '%s_d%.3f.json' % (outp, dm))

