"""Goodness of relaxation extreme points for lambda-boxes (agent dr5; numerical).  Usage: relax_extreme.py NBITS NBOX NDIR SEED RULE"""
import sys, time, subprocess, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicelib import *
NB, NBOX, NDIR, SEED = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); BH, BL, GL, KAP, K0 = map(float, sys.argv[5].split(','))
w = 2.0 ** -NB
d = np.load('Borsuk/agents/dr5/out/canon.npz'); CL = d['CL']
L1 = np.c_[CL[:, 3], CL[:, 4], CL[:, 0], CL[:, 1], CL[:, 2]]
key = np.floor(L1[:, :4] / w).astype(int); groups = {}
for i, k in enumerate(map(tuple, key)): groups.setdefault(k, []).append(i)
rng = np.random.default_rng(SEED); allk = sorted(groups, key=lambda k: -len(groups[k]))
ks = [allk[i] for i in rng.choice(len(allk), min(NBOX, len(allk)), replace=False)]
def W(s):
    D = np.zeros(5)
    for k, (p, q) in enumerate(PR): D[p] += s[k]; D[q] += s[k]
    w_ = BH * D; avg = (D[0] + D[1]) / 2
    for a_ in (0, 1): w_[a_] = BL * avg + GL * D[a_] + KAP * s[0] + K0
    return w_
p = subprocess.Popen(['Borsuk/agents/dr5/bin/celldiam'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
p.stdin.write('1000000000 0 8\n')
def ev(s):
    p.stdin.write(' '.join('%.12f' % v for v in s) + ' ' + ' '.join('%.12f' % v for v in W(s)) + '\n'); p.stdin.flush()
    o = p.stdout.readline().split(); return float(o[0]) if o[0] != 'nan' else np.nan
allv = []
for k in ks:
    lo = np.r_[np.array(k) * w, 0.0]; hi = lo + w; lo = np.maximum(lo, LMIN); hi = np.minimum(hi, LMAX)
    lo[4] = max(1 - hi[:4].sum(), lo[3], LMIN); hi[4] = min(1 - lo[:4].sum(), LMAX)
    S = Slice(np.zeros(10), np.full(10, 0.85)); S.lo[11:16] = lo; S.hi[11:16] = hi
    if not S.obbt(rounds=2, idx=list(range(11))): print('box', k, 'infeasible'); continue
    vals = []
    for t in range(NDIR):
        c = np.zeros(NV); c[:10] = rng.normal(size=10); c[:10] *= (rng.uniform(size=10) < 0.5)
        val, v = S.lpmax(c)
        if v is not None: vals.append((ev(v[:10]), v[:10]))
    vals.sort(key=lambda u: -u[0] if not np.isnan(u[0]) else 0)
    allv += [u[0] for u in vals]
    print('box lam_lo', np.round(lo, 4).tolist(), 'n', len(groups[k]), 'extreme pts max diam %.4f med %.4f' % (vals[0][0], np.median([u[0] for u in vals])), 'worst s', np.round(vals[0][1], 3).tolist(), flush=True)
print('overall max %.4f q90 %.4f' % (np.nanmax(allv), np.nanquantile(allv, .9)))

