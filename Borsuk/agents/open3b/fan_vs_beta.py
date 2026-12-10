"""fan_vs_beta.py - is the best CENTRAL simplex fan an optimal 5-colouring?  For each set: beta5 (largest-margin colouring, SAT
bisection on the far graph, contacts in distinct classes; c3b.max_margin) vs best central fan (20,000 Haar rotations + Nelder-Mead).
(open3b)  Usage: fan_vs_beta.py files..."""
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import sys; sys.path.insert(0, 'Borsuk/agents/open3b')
import numpy as np, c3b, subprocess
for f in sys.argv[1:]:
    X = np.load(f)[:, :4] if f.endswith('.npy') else c3b.load_q3(f)
    if len(X) > 700: X = np.vstack([X[:3], X[3:][np.random.default_rng(0).choice(len(X) - 3, 700, replace=False)]])
    t, col = c3b.max_margin(X, lo=0.6, hi=1.0, it=16)
    np.save((_paths_os.path.join(_paths_tmp(), 'fvb_X.npy')), X)
    out = subprocess.run([sys.executable, 'Borsuk/agents/open3b/eval_central.py', '20000', '10', '0.95', (_paths_os.path.join(_paths_tmp(), 'fvb_X.npy'))], capture_output=True, text=True).stdout.strip().split('\n')[-1]
    fan = float(out.split('best after NM')[-1])
    print(f'{f.split("/")[-1]:32s} n {len(X):4d}  beta5 {t:.4f}  best central fan {fan:.4f}  gap {fan - t:+.4f}', flush=True)

