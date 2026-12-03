"""run_drq.py — is FS_al blocked inside DRq (r > 77/208, outside T4h'/Lemma R'/Lemma P/direct cover and SNAP strips)? Fixed r = R0,
maximise T over (configuration, blocker) with lam_min >= lam*(R0) + 1e-3, eta_m >= H(R0) + 1e-3, d >= 0.0140 (SNAP strips); post-check
with low5's frontier.in_DRp. Seeds rescaled to R0. NUMERICAL (T is a lower bound of sup tau over DRq at R0).
Usage: run_drq.py R0 OUTPREFIX NHOP SIGMA SEED seed.json [...]"""
import sys, json, time, os, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, '../low5'))
from joint import *
import frontier
def lamstar(r):
    a = 77 / 208; lo, hi = 0.0, 2 / 27
    if r * (1 - 2 * hi) / (1 - hi) ** 2 >= a: return 2 / 27
    if r <= a: return 0.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if r * (1 - 2 * mid) / (1 - mid) ** 2 >= a: lo = mid
        else: hi = mid
    return lo
def Hr(r):
    f = lambda c, k: min(c, np.sqrt(max(r - k, 0)))
    return max(f(41 / 1024, 50463 / 136316), f(1 / 16, 50351 / 135868), f(3 / 64, 25251 / 68236), f(9 / 128, 25105 / 67652))
R0, outp, nhop, sig, seed = float(sys.argv[1]), sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
LAMF = lamstar(R0) + 1e-3; ETA = Hr(R0) + 1e-3; DMIN = 0.0140
rng = np.random.default_rng(seed); t0 = time.time()
print(json.dumps({'R0': R0, 'lam*': round(lamstar(R0), 5), 'H': round(Hr(R0), 5)}), flush=True)
def inDRq(z):
    P, b, X, r, T = unpack(z); d = facet_dists(P).min()
    snap = (r - d * d >= 0.369 and d < 0.0054) or (r - d * d >= 0.37 and d < 0.0139)
    return (not snap) and frontier.in_DRp(P, r)
def okz(info): return info['ineqmin'] > -1e-7 and info['eqviol'] < 1e-9 and info['Mmin_eig'] > 0
best = (-1, None)
for sf in sys.argv[6:]:
    D = json.load(open(sf)); P = np.array(D['P']); X = np.array(D['X']); b = np.array(D['b']); r = D['r']
    sc = np.sqrt(R0 / r); P = P * sc; X = X * sc
    pr = Prob('maxT', R0, lamfloor=LAMF, dmin=DMIN, etamin=ETA)
    z, info = pr.solve(start_from(P, X, b - b[0], R0, 0.9), 1500)
    ok = okz(info); member = inDRq(z) if ok else None
    print(json.dumps({'seed': os.path.basename(sf), 'T': round(info['T'], 6), 'ok': ok, 'inDRq': member, 'd': round(info['d'], 4), 'eta_min': round(info['eta_min'], 4), 'lam_min': round(info['lam_min'], 4), 'sec': round(time.time() - t0, 1)}), flush=True)
    if ok and member and info['T'] > best[0]: best = (info['T'], z); dump(z, info, outp + '_best.json')
cur = best
for h in range(nhop if cur[1] is not None else 0):
    P, b, X, r, T = unpack(cur[1]); s = sig * rng.uniform(0.2, 1.5)
    P2 = P + s * rng.normal(size=P.shape); P2 *= np.sqrt(R0) / np.linalg.norm(P2, axis=1, keepdims=True)
    X2 = X + s * rng.normal(size=X.shape); b2 = b + s * rng.normal(size=5); b2 -= b2[0]
    P2, W = align(P2); X2 = X2 @ W
    pr = Prob('maxT', R0, lamfloor=LAMF, dmin=DMIN, etamin=ETA)
    z, info = pr.solve(start_from(P2, X2, b2, R0, T), 1500)
    if okz(info) and info['T'] > cur[0] + 1e-7 and inDRq(z):
        cur = (info['T'], z); dump(z, info, outp + '_best.json')
        print(json.dumps({'hop': h, 'T': round(info['T'], 6), 'd': round(info['d'], 4), 'eta_min': round(info['eta_min'], 4), 'sec': round(time.time() - t0, 1)}), flush=True)
print('FINAL', R0, cur[0], round(time.time() - t0, 1))

