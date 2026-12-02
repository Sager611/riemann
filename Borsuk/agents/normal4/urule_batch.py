# urule_batch.py -- U-rule on finite admissible crux sets: fraction of random rotations that colour all partner-hull cells
import numpy as np, sys, glob, os
from urule import cells_of, cell_samples, score, haar
rng = np.random.default_rng(3)
NR = int(os.environ.get('NR','100'))
for fn in sys.argv[1:]:
    X = np.load(fn)
    if X.ndim != 2 or X.shape[1] != 4: print(fn, 'skip shape', X.shape); continue
    D2 = ((X[:,None,:]-X[None])**2).sum(-1) if len(X) < 3000 else None
    md = np.sqrt(D2.max()) if D2 is not None else float('nan')
    tol = float(os.environ.get('TOL','1e-9'))
    rr = float(np.max((X*X).sum(1)))
    cells = cells_of(X, r=rr, tol=tol)
    cs = [(i, cell_samples(g, rng, 30)) for i, g in cells]
    good = 0; worst = 0
    for t in range(NR):
        b, _ = score(haar(rng), cs)
        if b == 0: good += 1
        worst = max(worst, b)
    gens = [len(g) for _, g in cells]
    print(f'{os.path.basename(fn)}: r={rr:.4f} n={len(X)} maxdist={md:.6f} max|x|^2={np.max((X*X).sum(1)):.6f} cells={len(cs)} (max gens {max(gens) if gens else 0}) good rotations {good}/{NR}, worst #bad {worst}', flush=True)
