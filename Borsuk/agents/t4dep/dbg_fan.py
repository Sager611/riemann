import sys, time, resource, numpy as np
sys.path.insert(0, 'Borsuk/agents/t4dep')
from t4dlib import tet, starts, omega_parts
import cpd
q = [1, 1, 1, 1, 1, 0.727273]; X, r, lw = tet(q); cen, r2, A0, b0 = omega_parts(X, r); rng = np.random.default_rng(1)
exec(open('Borsuk/agents/t4dep/cpdsearch.py').read().split("kinds = ['t4'")[0].split("X, r, lw = tet(q)")[1].split('\n', 1)[1])
th = init('fan'); col = list(range(5))
_ev = cpd.evaluate
def ev(*a, **k):
    t = time.time(); out = _ev(*a, **k); print('   eval', round(time.time() - t, 2), 'acts', len(out[2]), 'rss', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, flush=True); return out
cpd.evaluate = ev
th2, val, cm = cpd.slp(th, col, cen, r2, A0, b0, 40, log=True)
print('done', val)
