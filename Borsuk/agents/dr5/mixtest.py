"""Goodness of mixtures of R' samples (agent dr5; numerical).  For random pairs of canonical samples, evaluate max cell diameter
at the midpoint with (a) powd:BETA + KAPPA*[light], (b) best weights (Nelder-Mead).  Usage: mixtest.py NPAIR SEED BETA KAPPA"""
import sys, json, subprocess, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
d = np.load('Borsuk/agents/dr5/out/canon.npz'); C = d['C']
NP, SEED, BETA, KAP = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
rng = np.random.default_rng(SEED)
p = subprocess.Popen(['Borsuk/agents/dr5/bin/celldiam'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
p.stdin.write('1000000000 0 10\n')
def ev(s, W):
    p.stdin.write(' '.join('%.12f' % v for v in s) + ' ' + ' '.join('%.12f' % v for v in W) + '\n'); p.stdin.flush()
    out = p.stdout.readline().split(); return float(out[0]) if out[0] != 'nan' else np.nan
def Dvec(s):
    D = np.zeros(5)
    for k, (a, b) in enumerate(PR): D[a] += s[k]; D[b] += s[k]
    return D
def rule(s): W = BETA * Dvec(s); W[3] += KAP; W[4] += KAP; return W
res = []
for t in range(NP):
    i, j = rng.choice(len(C), 2, replace=False); lamb = rng.uniform(0.3, 0.7)
    s = lamb * C[i] + (1 - lamb) * C[j]
    fr = ev(s, rule(s)); fi = ev(C[i], rule(C[i])); fj = ev(C[j], rule(C[j]))
    obj = lambda w4: ev(s, np.r_[0.0, w4])
    W0 = rule(s); W0 -= W0[0]
    r_ = minimize(obj, W0[1:], method='Nelder-Mead', options={'maxfev': 100, 'initial_simplex': W0[1:] + 0.02 * np.r_[np.zeros((1, 4)), np.eye(4)]})
    res.append((fr, r_.fun, fi, fj, np.linalg.norm(C[i] - C[j])))
R = np.array(res)
print('rule at mid: max %.4f q90 %.4f | best at mid: max %.4f q90 %.4f | rule at ends: max %.4f' % (np.nanmax(R[:, 0]), np.nanquantile(R[:, 0], .9), np.nanmax(R[:, 1]), np.nanquantile(R[:, 1], .9), np.nanmax(R[:, 2:4])))
print('mid - mean(ends) for rule: max %.4f mean %.4f' % (np.nanmax(R[:, 0] - (R[:, 2] + R[:, 3]) / 2), np.nanmean(R[:, 0] - (R[:, 2] + R[:, 3]) / 2)))
for row in R[np.argsort(-R[:, 1])[:5]]: print(np.round(row, 4))

