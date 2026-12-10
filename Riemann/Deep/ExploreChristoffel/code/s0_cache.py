# analysis s0: cache zeta zeros (n <= 300 exact from mpmath, rest from ExploreHelio file, |err| < 1e-9 for n > 100) and theta, theta' for n <= 3000.
import os as _paths_os
from pathlib import Path as _paths_Path
import numpy as np, mpmath as mp, time
mp.mp.dps = 30
t0 = time.time()
zf = np.load((str(_paths_Path(__file__).resolve().parents[4]) + '/Riemann/Deep/ExploreHelio/results/zeta_zeros.npy'))
g = zf.copy()
for n in range(1, 301):
    g[n - 1] = float(mp.zetazero(n).imag)
K = 3000
th = np.array([float(mp.siegeltheta(t)) for t in g[:K]])
th1 = np.array([float(mp.siegeltheta(t, derivative=1)) for t in g[:K]])
np.savez((_paths_os.environ.get('RIEMANN_PATH_9768267509', 'input-9768267509.npz')), g=g, th=th, th1=th1)
print('cached', len(g), 'zeros; theta for', K, f'{time.time()-t0:.1f}s')
