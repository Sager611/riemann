"""Per-slice rule tuning (agent dr5; numerical).  Q_j = cover facets (agg npz) + slice + sum s >= D0 + r range + lazy PSD/eta cuts.
Test set: LP extreme points of Q_j (random objectives) + MCMC samples in the slice.  Minimises max cell diameter (bin/celldiam)
over rule params (BH, BL, GL, KAP, K0) by Nelder-Mead.  Usage: tune_rule.py T0 T1 AGG.npz NEXT SEED OUT.json [x0]"""
import sys, json, subprocess, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicetree import QPoly, PR
from dr5lib import D0P7
a = sys.argv; T0, T1 = float(a[1]), float(a[2]); G = np.load(a[3]); NEXT, SEED, OUT = int(a[4]), int(a[5]), a[6]
x0 = np.array([float(v) for v in a[7].split(',')]) if len(a) > 7 else np.array([0.25, 0.25, 0.0, 0.03, 0.0])
DIRS = np.load('Borsuk/agents/dr5/out/dirs3.npy'); beta = G['beta']
def buildQ(G, T0, T1):
    A = [np.r_[d, 0.0] for d in DIRS]; b = list(beta + 1e-7)
    A.append(np.r_[-np.ones(10), 0.0]); b.append(-D0P7)
    bounds = [(0, 0.92)] * 10 + [(3/8, float(G['rmax']) + 1e-7)]; bounds[0] = (T0, T1)
    return QPoly(np.array(A), np.array(b), bounds)
Q = buildQ(G, T0, T1); Q.tighten(); rng = np.random.default_rng(SEED)
pts = []
for t in range(NEXT):
    g = np.zeros(11); g[:10] = rng.normal(size=10) * (rng.uniform(size=10) < 0.6); v, y = Q.lpmax(0.0, g)
    if y is not None: pts.append(y[:10])
S1 = np.load('Borsuk/agents/dr5/out/sorted_samples.npy'); S2 = np.load('Borsuk/agents/dr5/out/rr_sorted.npz')['S']; S = np.vstack([S1, S2])
samp = S[(S[:, 0] >= T0) & (S[:, 0] <= T1)]
if len(samp) > 100: samp = samp[rng.choice(len(samp), 100, replace=False)]
TEST = np.vstack([np.array(pts), samp]) if len(samp) else np.array(pts)
import os; p = subprocess.Popen([os.environ.get('CELLDIAM', 'Borsuk/agents/dr5/bin/celldiam')], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
p.stdin.write('1000000000 0 6\n')
def W(s, x):
    BH, BL, GL, KAP, K0 = x; D = np.zeros(5)
    for k, (p_, q_) in enumerate(PR): D[p_] += s[k]; D[q_] += s[k]
    w = BH * D; avg = (D[0] + D[1]) / 2
    for l in (0, 1): w[l] = BL * avg + GL * D[l] + KAP * s[0] + K0
    return w
def F(x, ret=False):
    vals = []
    for s in TEST:
        p.stdin.write(' '.join('%.12f' % v for v in s) + ' ' + ' '.join('%.12f' % v for v in W(s, x)) + '\n'); p.stdin.flush()
        o = p.stdout.readline().split(); vals.append(float(o[0]) if o[0] != 'nan' else 2.0)
    vals = np.array(vals); return vals if ret else vals.max()
f0 = F(x0)
res = minimize(F, x0, method='Nelder-Mead', options={'maxfev': 120, 'xatol': 1e-4, 'fatol': 1e-5, 'initial_simplex': x0 + np.r_[np.zeros((1, 5)), 0.03 * np.eye(5)]})
vals = F(res.x, True); n_ext = len(pts)
out = {'slice': [T0, T1], 'n_ext': n_ext, 'n_samp': len(TEST) - n_ext, 'f_x0': round(f0, 5), 'f_best': round(float(res.fun), 5), 'x': np.round(res.x, 5).tolist(),
       'max_ext': round(float(vals[:n_ext].max()), 5), 'max_samp': round(float(vals[n_ext:].max()), 5) if len(TEST) > n_ext else None}
print(json.dumps(out)); json.dump(out, open(OUT, 'w'))

