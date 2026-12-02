import json, sys, numpy as np
rows = [json.loads(l) for f in sys.argv[1:] for l in open(f)]
S = np.array([r['s'] for r in rows]); L = np.array([r['lam'] for r in rows]); W = np.array([r['Wbest'] for r in rows]); fb = np.array([r['fbest'][0] for r in rows])
PR = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)]
D = np.zeros((len(S), 5))
for k, (a, b) in enumerate(PR): D[:, a] += S[:, k]; D[:, b] += S[:, k]
for name, X in [('s', np.c_[np.ones(len(S)), S]), ('s+lam', np.c_[np.ones(len(S)), S, L[:, :4]]), ('D', np.c_[np.ones(len(S)), D]), ('D+lam', np.c_[np.ones(len(S)), D, L[:, :4]]), ('lam', np.c_[np.ones(len(S)), L[:, :4]])]:
    res = []
    for a in range(1, 5):
        c, *_ = np.linalg.lstsq(X, W[:, a] - W[:, 0], rcond=None); res.append((W[:, a] - W[:, 0] - X @ c).std())
    print(name, 'resid std per weight', np.round(res, 4))
# how flat is the optimum? perturbation sensitivity not available; print typical Wbest
print(np.round(W[:8], 3))

