import glob, json, re, collections, numpy as np, sys
sys.path.insert(0, 'Borsuk/agents/dr5')
SL = ['0 0.26', '0.26 0.3', '0.3 0.34', '0.34 0.38', '0.38 0.42', '0.42 0.46', '0.46 0.5', '0.5 0.54', '0.54 0.58', '0.58 0.62', '0.62 0.66', '0.66 0.7', '0.7 0.74', '0.74 0.78', '0.78 0.92']
for sl in SL:
    a, b = sl.split(); old = np.load('Borsuk/agents/dr5/out/aggB_%s_%s.npz' % (a, b)); beta_old = old['beta']; rmax_old = float(old['rmax'])
    done = set(); feas = []
    for f in glob.glob('Borsuk/agents/dr5/aws/cov7B/s_%s_%s_*.jsonl' % (a, b)):
        for l in open(f):
            try: J = json.loads(l)
            except Exception: continue
            if J['i'] >= 2088:
                done.add(J['i'])
                if J['ok']: feas.append(J)
    if feas:
        V = np.array([[v if v is not None else -np.inf for v in r['vals']] for r in feas]); bmax = V.max(0)
        exc = bmax - beta_old; rm = max(r['shi'][10] for r in feas)
        print('%-10s extra done %4d/1391 feasible %4d  max excess over old beta %.4g (n facets above: %d)  rmax extra %.5f old %.5f' % (sl, len(done), len(feas), exc.max(), int((exc > 1e-9).sum()), rm, rmax_old))
    else: print('%-10s extra done %4d/1391 feasible 0' % (sl, len(done)))
