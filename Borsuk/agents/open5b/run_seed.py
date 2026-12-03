"""run_seed.py — seeded continuation + basin hopping for the aligned-fan frontier r_al*(dmin) (max r with a T = 1 KKM blocker, d >= dmin).
NUMERICAL. Seeds: open5 D5 certificates (contacts5/x/y/b in H) or joint.py solutions (P/X/b).
Usage: run_seed.py OUTPREFIX DMIN NHOP SIGMA SEED seedfile [seedfile ...]"""
import sys, json, time, numpy as np
from fractions import Fraction as Fr
sys.path.insert(0, __import__('os').path.dirname(__file__))
from joint import *

def load_seed(path):
    D = json.load(open(path))
    if 'contacts5' in D and 'x' in D:
        f = lambda L: np.array([[float(Fr(t)) for t in p] for p in L])
        P = f(D['contacts5']) @ BH; X = np.vstack([f(D['x']), f(D['y'])]) @ BH
        b = np.array([float(Fr(t)) for t in D['b']]) / np.sqrt(0.8)
        if 'frame5' in D:
            V = f(D['frame5']) @ BH; V /= np.linalg.norm(V, axis=1, keepdims=True)
            if np.abs(V - U).max() > 1e-9: return None          # only seeds whose frame is the aligned U
        return P, X, b - b[0]
    P = np.array(D['P']); X = np.array(D['X']); b = np.array(D['b']); return P, X, b - b[0]

def realign(P, X):
    P2, W = align(P); return P2, X @ W

outp, dm, nhop, sig, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); t0 = time.time()
best = (0, None, None)
for sf in sys.argv[6:]:
    S = load_seed(sf)
    if S is None: print(json.dumps({'seed': sf, 'skip': 'frame'})); continue
    P, X, b = S; P, X = realign(P, X)
    r = float((P ** 2).sum(1).mean())
    pr = Prob('maxr', 1.0, dmin=dm)
    z, info = pr.solve(start_from(P, X, b, r, 1.0), 2000)
    ok = info['ineqmin'] > -1e-7 and info['eqviol'] < 1e-9 and info['Mmin_eig'] > 0
    print(json.dumps({'seed': sf, 'r': round(info['r'], 6), 'ok': ok, 'd': round(info['d'], 4), 'sec': round(time.time() - t0, 1)}), flush=True)
    if ok and info['r'] > best[0]: best = (info['r'], z, sf)
if best[1] is None: print('NO FEASIBLE SEED'); sys.exit(0)
dump(best[1], {'r': best[0], 'seed': best[2]}, outp + '_best.json')
cur = best
for h in range(nhop):
    P, b, X, r, T = unpack(cur[1])
    s = sig * rng.uniform(0.2, 1.5)
    P2 = P + s * rng.normal(size=P.shape); P2 *= np.sqrt(r) / np.linalg.norm(P2, axis=1, keepdims=True)
    X2 = X + s * rng.normal(size=X.shape); b2 = b + s * rng.normal(size=5); b2 -= b2[0]
    P2, X2 = realign(P2, X2)
    pr = Prob('maxr', 1.0, dmin=dm)
    z, info = pr.solve(start_from(P2, X2, b2, r, 1.0), 2000)
    ok = info['ineqmin'] > -1e-7 and info['eqviol'] < 1e-9 and info['Mmin_eig'] > 0
    if ok and info['r'] > cur[0] + 1e-7:
        cur = (info['r'], z, cur[2]); dump(z, {'r': cur[0], 'hop': h}, outp + '_best.json')
        print(json.dumps({'hop': h, 'r': round(info['r'], 6), 'd': round(info['d'], 4), 'lam_min': round(info['lam_min'], 4), 'sigma': round(s, 4), 'sec': round(time.time() - t0, 1)}), flush=True)
print('FINAL', dm, cur[0], round(time.time() - t0, 1))

