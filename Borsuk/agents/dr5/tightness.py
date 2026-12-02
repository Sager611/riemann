"""Tightness of the lambda-box relaxation vs MCMC samples (agent dr5; numerical).  Usage: tightness.py NBITS NBOX SEED CUTS"""
import sys, time, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from slicelib import *
NB, NBOX, SEED, CUTS = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4] == '1'
w = 2.0 ** -NB
S1 = np.load('Borsuk/agents/dr5/out/sorted_samples.npy')
d = np.load('Borsuk/agents/dr5/out/canon.npz'); CL = d['CL']   # canon lam: 0,1,2 heavies inc, 3 lightest, 4 second
L1 = np.c_[CL[:, 3], CL[:, 4], CL[:, 0], CL[:, 1], CL[:, 2]]
key = np.floor(L1[:, :4] / w).astype(int)
groups = {}
for i, k in enumerate(map(tuple, key)): groups.setdefault(k, []).append(i)
rng = np.random.default_rng(SEED); ks = sorted(groups, key=lambda k: -len(groups[k]))[:NBOX]
for k in ks:
    idx = groups[k]; lo = np.r_[np.array(k) * w, 0.0]; hi = lo + w
    lo = np.maximum(lo, LMIN); hi = np.minimum(hi, LMAX)
    lo[4] = max(1 - hi[:4].sum(), lo[3], LMIN); hi[4] = min(1 - lo[:4].sum(), LMAX)
    S = Slice(np.zeros(10), np.full(10, 0.85)); S.lo[11:16] = lo; S.hi[11:16] = hi
    if not CUTS: S.lpmax_orig = S.lpmax; S.lpmax = lambda c, cuts=False, maxit=40, _f=S.lpmax_orig: _f(c, cuts=False)
    t0 = time.time(); ok = S.obbt(rounds=3, idx=list(range(11)))
    smin = S1[idx].min(0); smax = S1[idx].max(0)
    print('box', np.round(lo, 4).tolist(), 'n', len(idx), 'ok', ok, 't', round(time.time() - t0, 1))
    if ok:
        print('  relax lo', np.round(S.lo[:10], 3).tolist()); print('  samp  lo', np.round(smin, 3).tolist())
        print('  relax hi', np.round(S.hi[:10], 3).tolist()); print('  samp  hi', np.round(smax, 3).tolist())

