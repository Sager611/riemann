"""atlas_admit.py (agent t4dep): ADMISSION of a finite atlas (frames json from atlas_cegar.py) on the exact blockers at the SAME configuration
(blockers.py names): value = min over frames and offsets of the max monochromatic distance (random + Nelder-Mead over offsets; numerical).
Usage: atlas_admit.py FRAMES.json NAME [NAME ...]"""
import sys, os, json
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import blockers
F = json.load(open(sys.argv[1])); Vs = [np.array(V) for V in F['frames']]; names = sys.argv[2:]; rng = np.random.default_rng(3)
for B in blockers.load_all():
    if B['name'] not in names: continue
    X = B['Xf']; D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); I, J = np.nonzero(np.triu(D >= 0.5, 1)); d = D[I, J]
    def val(b, V):
        lab = np.argmax(X @ V.T + np.r_[0, b], 1); same = lab[I] == lab[J]; return float(d[same].max()) if same.any() else 0.5
    per = []
    for V in Vs:
        best = min((val(b, V), tuple(b)) for b in rng.normal(scale=0.15, size=(3000, 4)))
        res = minimize(lambda b: val(b, V), np.array(best[1]), method='Nelder-Mead', options={'maxiter': 2000})
        per.append(round(min(best[0], res.fun), 5))
    print('%-22s frames %d: best %.5f  per-frame %s' % (B['name'], len(Vs), min(per), per))
