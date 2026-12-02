"""Aggregate cover results of one slice: beta per facet = max over feasible boxes (agent dr5).  Usage: cov_agg.py T0 T1 DIR OUT.npz"""
import sys, glob, json, numpy as np
T0, T1, DIR, OUT = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3], sys.argv[4]
rows = []
for f in sorted(glob.glob('%s/s_%s_%s_*.jsonl' % (DIR, sys.argv[1], sys.argv[2]))):
    rows += [json.loads(l) for l in open(f)]
feas = [r for r in rows if r['ok']]
print('slice', T0, T1, 'boxes', len(rows), 'feasible', len(feas))
if not feas: np.savez(OUT, empty=True); sys.exit()
V = np.array([[v if v is not None else -np.inf for v in r['vals']] for r in feas]); beta = V.max(0)
slo = np.array([r['slo'] for r in feas]); shi = np.array([r['shi'] for r in feas])
rmax = shi[:, 10].max(); lamlo = slo[:, 11:16].min(0); lamhi = shi[:, 11:16].max(0)
print(' s upper', np.round(beta[:10], 4).tolist()); print(' r max', round(rmax, 5), 'lam lo', np.round(lamlo, 4).tolist(), 'lam hi', np.round(lamhi, 4).tolist())
print(' t total', round(sum(r['t'] for r in rows), 1), 'max ncuts', max(r['ncuts'] for r in feas))
np.savez(OUT, empty=False, beta=beta, rmax=rmax, lamlo=lamlo, lamhi=lamhi, nfeas=len(feas))

