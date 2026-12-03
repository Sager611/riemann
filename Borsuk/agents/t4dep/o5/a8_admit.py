"""a8_admit.py (agent t4dep): ADMISSION of a RELATIVE atlas (frames M_j relative to the Procrustes-aligned frame U(P), learned by
atlas_cegar.py at a source configuration) on ALL exact blockers, each at its own configuration: value = min over the frames U(P) M_j and
offsets of the max monochromatic distance (random + Nelder-Mead; numerical upper bound of the atlas's best on that set).
Usage: a8_admit.py SRC_CONF.json SRC_FRAMES.json M OUT.jsonl [NAME_PREFIX ...]"""
import sys, os, json
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'ext')); sys.path.insert(0, HERE)
import blockers, kkm_block
from atlas_cegar import load_conf
Ps, rs = load_conf(sys.argv[1]); F = json.load(open(sys.argv[2])); M = int(sys.argv[3]); OUT = sys.argv[4]; PRE = tuple(sys.argv[5:]) or ('',)
Ual = kkm_block.frame(Ps, 'al'); Ms = [np.linalg.pinv(Ual) @ np.array(V) for V in F['frames'][:M]]
rng = np.random.default_rng(5); fo = open(OUT, 'a')
for B in blockers.load_all():
    if not B['name'].startswith(PRE): continue
    X = B['Xf']; P = X[:5]; U2 = kkm_block.frame(P, 'al'); Vs = [U2 @ Mj for Mj in Ms]
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(2)); fl = 0.5 if len(X) <= 100 else 0.8
    I, J = np.nonzero(np.triu(D >= fl, 1)); d = D[I, J]; o = np.argsort(-d); I, J, d = I[o], J[o], d[o]
    def val(b, V):
        lab = np.argmax(X @ V.T + np.r_[0, b], 1); same = lab[I] == lab[J]; k = np.argmax(same); return float(d[k]) if same[k] else fl
    per = []
    for V in Vs:
        cand = sorted((val(b, V), tuple(b)) for b in rng.normal(scale=0.15, size=(1500 if len(X) <= 100 else 300, 4)))
        best = cand[0][0]
        for v0, b0 in cand[:3]:
            res = minimize(lambda b: val(b, V), np.array(b0), method='Nelder-Mead', options={'maxiter': 1500}); best = min(best, res.fun)
        per.append(round(best, 5))
    rec = {'name': B['name'], 'r': round(B['rf'], 6), 'n': len(X), 'atlas_best': min(per), 'aligned_alone': per[0], 'per_frame': per}
    fo.write(json.dumps(rec) + '\n'); fo.flush(); print(json.dumps(rec), flush=True)
