"""run_r5.py — FS_al frontier INSIDE R5 near r_B: maximise r at T = 1 with lam_min >= 2/27 + 1e-3 (excludes Lemma R'), eta_m >= ETAMIN
(default 0.0626 > max H(r) on r <= r_B: excludes Lemma P (a)-(d)), d >= DMIN (default 0.014: excludes both SNAP strips); post-check with
low5's frontier.in_DRp (direct cover). Seeds: joint.py solutions. NUMERICAL. Usage: run_r5.py OUTPREFIX NHOP SIGMA SEED seed.json [...]"""
import sys, json, time, os, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, '../low5'))
from joint import *
import frontier
ETAMIN = float(os.environ.get('ETAMIN', '0.0626')); DMIN = float(os.environ.get('DMIN', '0.014')); LAMF = 2 / 27 + 1e-3
outp, nhop, sig, seed = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed); t0 = time.time()
def inR5(z):
    P, b, X, r, T = unpack(z); d = facet_dists(P).min()
    snap = (r - d * d >= 0.369 and d < 0.0054) or (r - d * d >= 0.37 and d < 0.0139)
    t4 = (r > 77 / 208) and not frontier.in_DRp(P, r)
    return (not snap) and (not t4)
def okz(info): return info['ineqmin'] > -1e-7 and info['eqviol'] < 1e-9 and info['Mmin_eig'] > 0
best = (0, None)
for sf in sys.argv[5:]:
    D = json.load(open(sf)); P = np.array(D['P']); X = np.array(D['X']); b = np.array(D['b']); r = D['r']
    pr = Prob('maxr', 1.0, lamfloor=LAMF, dmin=DMIN, etamin=ETAMIN)
    z, info = pr.solve(start_from(P, X, b - b[0], r, 1.0), 1500)
    ok = okz(info); member = inR5(z) if ok else None
    print(json.dumps({'seed': os.path.basename(sf), 'r': round(info['r'], 6), 'ok': ok, 'inR5': member, 'd': round(info['d'], 4), 'eta_min': round(info['eta_min'], 4), 'lam_min': round(info['lam_min'], 4), 'sec': round(time.time() - t0, 1)}), flush=True)
    if ok and member and info['r'] > best[0]: best = (info['r'], z); dump(z, info, outp + '_best.json')
cur = best
for h in range(nhop if cur[1] is not None else 0):
    P, b, X, r, T = unpack(cur[1]); s = sig * rng.uniform(0.2, 1.5)
    P2 = P + s * rng.normal(size=P.shape); P2 *= np.sqrt(r) / np.linalg.norm(P2, axis=1, keepdims=True)
    X2 = X + s * rng.normal(size=X.shape); b2 = b + s * rng.normal(size=5); b2 -= b2[0]
    P2, W = align(P2); X2 = X2 @ W
    pr = Prob('maxr', 1.0, lamfloor=LAMF, dmin=DMIN, etamin=ETAMIN)
    z, info = pr.solve(start_from(P2, X2, b2, r, 1.0), 1500)
    if okz(info) and info['r'] > cur[0] + 1e-7 and inR5(z):
        cur = (info['r'], z); dump(z, info, outp + '_best.json')
        print(json.dumps({'hop': h, 'r': round(info['r'], 6), 'd': round(info['d'], 4), 'eta_min': round(info['eta_min'], 4), 'sec': round(time.time() - t0, 1)}), flush=True)
print('FINAL', cur[0], round(time.time() - t0, 1))

