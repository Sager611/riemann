"""Pilot: LP-method margin on an empirical cover polytope Q (NOT rigorous; tests the single-polytope hypothesis) (agent dr5).
Q = {y = (s, r) : c_i.s <= beta_i (sample max + SLACK), s >= 0, sum s >= D0P7, r in [3/8, 0.3795], t0 <= s_01 <= t1} + lazy PSD cuts.
Rule: W = BETA*D_a(s) + KAPPA*[a in {0, 1}] (sorted labelling, 0/1 = two lightest).
Usage: pilot_Q.py T0 T1 SLACK BH,BL,GL,KAP,K0 NDIR SEED CELLS"""
import sys, time, json, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from boxlib import *
from dr5lib import D0P7
a = sys.argv; T0, T1, SL = map(float, a[1:4]); BH, BL, GL, KAP, K0 = map(float, a[4].split(',')); ND, SEED = int(a[5]), int(a[6]); CELLS = [int(c) for c in a[7].split(',')]
S1 = np.load('Borsuk/agents/dr5/out/sorted_samples.npy'); S2 = np.load('Borsuk/agents/dr5/out/rr_sorted.npz')['S']
S = np.vstack([S1, S2]); rng = np.random.default_rng(SEED)
DIRS = list(np.load('Borsuk/agents/dr5/out/dirs1.npy'))
for t in range(60):
    v = rng.normal(size=10); DIRS.append(v / np.linalg.norm(v))
A = []; b = []
SLC = S[(S[:, 0] >= T0 - 0.01) & (S[:, 0] <= T1 + 0.01)]   # slice-specific empirical bounds
for i in range(10):
    for j in range(i + 1, 10):
        for sg in (1, -1):
            v = np.zeros(10); v[i] = 1; v[j] = sg; DIRS.append(v / np.sqrt(2))
for d in DIRS:
    A.append(np.r_[d, 0.0]); b.append((SLC @ d).max() + SL * np.linalg.norm(d, 1) / np.sqrt(10))
A.append(np.r_[-np.ones(10), 0.0]); b.append(-D0P7)
e = np.zeros(11); e[0] = 1; A.append(e); b.append(T1); A.append(-e); b.append(-T0)
bnds = [(0, 1)] * 10 + [(3/8, 0.3795)]
P = Poly(np.array(A), np.array(b), bnds); ok = P.tighten() and tighten_psd(P)
print(json.dumps({'slice': [T0, T1], 'ok': ok, 'ylo': P.ylo.round(3).tolist(), 'yhi': P.yhi.round(3).tolist(), 'nsamp_in_slice': int(np.sum((S[:, 0] >= T0) & (S[:, 0] <= T1)))}), flush=True)
if not ok: sys.exit()
inside = S[(S[:, 0] >= T0) & (S[:, 0] <= T1)]
yc = np.r_[inside.mean(0), 0.3752] if len(inside) else (P.ylo + P.yhi) / 2
W0 = np.zeros(5); W0[0] = W0[1] = K0; Wm = np.zeros((5, 11))
Dm = np.zeros((5, 11))
for k, (p, q) in enumerate(PR): Dm[p, k] = 1; Dm[q, k] = 1
for h in (2, 3, 4): Wm[h] = BH * Dm[h]
for l in (0, 1): Wm[l] = BL * (Dm[0] + Dm[1]) / 2 + GL * Dm[l]; Wm[l, 0] += KAP
for i in CELLS:
    F = Frame(i, W0, Wm); E, eps, c = F.at(yc); L = np.linalg.cholesky(E); vals = []; t0 = time.time(); worst = None
    for t in range(ND):
        u = rng.normal(size=4); x = np.linalg.solve(L.T, u / np.linalg.norm(u))
        v, z, Ys = corner_check2(F, P, x, x, [yc])
        vals.append(v)
        if worst is None or v > worst[0]: worst = (v, Ys[-1])
    vals = np.array(vals)
    print(json.dumps({'cell': i, 'max': round(float(vals.max()), 5), 'q90': round(float(np.quantile(vals, .9)), 5), 'med': round(float(np.median(vals)), 5),
                      'nfail': int(np.sum(vals >= 0)), 't_per_dir': round((time.time() - t0) / ND, 3), 'worst_y': np.round(worst[1], 3).tolist()}), flush=True)



