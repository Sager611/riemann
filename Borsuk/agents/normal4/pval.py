# pval.py S.npy : compare lensconf_p (C) with pairconf.py (Python) edge sets at eps = 0 and eps = 2 (FRAME env as usual)
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, subprocess, os, sys, json
os.environ.setdefault('LENSCONF', os.path.join(os.path.dirname(os.path.abspath(__file__)), (_paths_os.environ.get('RIEMANN_PATH_A02216B963', 'input-a02216b963'))))
import fixed_test as ft
import xconf_lib as xl
S = np.load(sys.argv[1]); n = len(S)
r = 1/3; R = np.sqrt(r); C = ft.PB
def rows_minus(y):
    D = y[None] - C; return np.vstack([y[None], D]), np.r_[(y @ y + 1 - r) / 2, (D * D).sum(1) / 2]
def rows_plus(y, s):
    D = y[None] - C; return np.vstack([-y[None], -D]), np.r_[(y @ y + 1 - (R + s) ** 2) / 2, ((D * D).sum(1) + 1 - (1 + s) ** 2) / 2]
ft.write_pts((_paths_os.path.join(_paths_tmp(), 'pval.pts')), S)
for e in [0.0, 2.0]:
    env = dict(os.environ)
    if e > 0: env['PEPS'] = str(e)
    else: env.pop('PEPS', None)
    subprocess.run([ft.BIN, 'pairs', (_paths_os.path.join(_paths_tmp(), 'pval.pts')), (_paths_os.path.join(_paths_tmp(), 'pval.edges'))], check=True, env=env)
    E = np.fromfile((_paths_os.path.join(_paths_tmp(), 'pval.edges')), sep=' ').reshape(-1, 4); Ec = set(map(tuple, E[:, :2].astype(int).tolist()))
    s = 2 * np.sin(np.radians(e) / 2) + (1e-6 if e > 0 else 0)
    Dm = np.sqrt(((S[:, None] - S[None]) ** 2).sum(-1)); Ep = set()
    for i in range(n):
        for j in range(i + 1, n):
            if Dm[i, j] > 1 + 1e-9 or Dm[i, j] < 2 - 2 * R - s - 1e-9: continue
            vs = []
            for (a, b_) in ((i, j), (j, i)):
                d = S[a] - S[b_]; Am, bm = rows_minus(S[a]); Ap, bp = rows_plus(S[b_], s)
                vs.append(xl.ldp(np.vstack([Am, Ap, d[None]]), np.r_[bm, bp, d @ d / 2]))
            if min(vs) <= 1 + 1e-9: Ep.add((i, j))
    print(json.dumps({'eps': e, 'C_edges': len(Ec), 'py_edges': len(Ep), 'only_C': len(Ec - Ep), 'only_py': len(Ep - Ec)}))
