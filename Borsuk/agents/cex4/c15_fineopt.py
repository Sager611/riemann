import sys, os, time, numpy as np
from scipy.optimize import minimize
r_val = float(sys.argv[1]); p0 = [float(x) for x in sys.argv[2].split(',')]; NR = int(sys.argv[3]) if len(sys.argv) > 3 else 2
src = open('Borsuk/agents/cex4/c15_stab2.py').read().split('t0 = time.time()')[0]
sys.argv = ['x', str(r_val), '2', '0', '7']; g = {}; exec(src, g)
rng = np.random.default_rng(7); t0 = time.time()
f = lambda q: -g['score'](g['sym_par'](q))
best = (-f(np.array(p0)), np.array(p0))
for st in range(NR + 1):
    x0 = best[1] + (rng.normal(size=4) * [0.3, 1.5, 0.3, 1.5] if st else 0)
    res = minimize(f, x0, method='Nelder-Mead', options={'maxiter': 250, 'xatol': 1e-5, 'fatol': 1e-6})
    if -res.fun > best[0]: best = (-res.fun, res.x)
    print('r %.4f start %d: %.4f  best %.4f  params %s  [%.0f s]' % (r_val, st, -res.fun, best[0], np.round(best[1], 4), time.time() - t0), flush=True)
v, bw, fr = g['score'](g['sym_par'](best[1]), True)
print('FINE r %.4f (grid %s deg): depth %.4f (worst β %.2f, blocked %.4f) params %s' % (r_val, os.environ.get('BSTEP'), v, bw, fr, ','.join('%.5f' % x for x in best[1])))
