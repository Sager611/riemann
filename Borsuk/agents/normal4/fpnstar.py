# fpnstar.py S.npy EPS1,EPS2,... : FPN* test (SINGULAR.md s8): G*_eps = pairs with 1 - 2 sin(eps/2) <= |y - z| <= 1 whose pair-lenses
# eps-conflict (lensconf_p superset test, PBAND=1); 5-colourability by CaDiCaL (contacts pre-coloured). FRAME env as in fixed_test.
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, subprocess, os, sys, json, time
os.environ.setdefault('LENSCONF', os.path.join(os.path.dirname(os.path.abspath(__file__)), (_paths_os.environ.get('RIEMANN_PATH_A02216B963', 'input-a02216b963'))))
import fixed_test as ft
from pysat.solvers import Cadical153
S = np.load(sys.argv[1]); n = len(S); t0 = time.time()
fn = (_paths_os.path.join(_paths_tmp(), 'fpns_%d.pts')) % os.getpid(); fe = (_paths_os.path.join(_paths_tmp(), 'fpns_%d.edges')) % os.getpid(); ft.write_pts(fn, S)
for e in [float(x) for x in sys.argv[2].split(',')]:
    env = dict(os.environ); env['PEPS'] = str(e); env['PBAND'] = '1'
    subprocess.run([ft.BIN, 'pairs', fn, fe], check=True, env=env, stderr=subprocess.DEVNULL)
    E = np.fromfile(fe, sep=' ').reshape(-1, 4)[:, :2].astype(np.int64)
    dmin = 1 - 2 * np.sin(np.radians(e) / 2)
    D = np.sqrt(((S[:, None] - S[None]) ** 2).sum(-1)); band = int(((D >= dmin - 1e-9) & (D <= 1 + 1e-9)).sum() // 2)
    Sv = Cadical153()
    for k in range(n): Sv.add_clause([int(5 * k + c + 1) for c in range(5)])
    for i, j in E:
        for c in range(5): Sv.add_clause([int(-(5 * i + c + 1)), int(-(5 * j + c + 1))])
    for k in range(3): Sv.add_clause([5 * k + k + 1])
    ok = Sv.solve(); Sv.delete()
    print(json.dumps({'set': sys.argv[1], 'n': n, 'eps': e, 'band_lo': round(dmin, 5), 'band_pairs': band, 'aligned_edges': int(len(E)), 'sat': bool(ok), 'sec': round(time.time() - t0, 1)}), flush=True)
