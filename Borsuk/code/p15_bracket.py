# beta5 brackets (sampled, CEGAR + kissat) of H(u) ∩ B(Q_k, 1) for extra contact points Q_k (renormalised to |Q|^2 = rho).
import numpy as np, sys, json
sys.path.insert(0, 'Borsuk/code')
from p6_survey import boundary, cegar
from p6_pd import body
u = json.loads(sys.argv[1]); extra = np.array(json.loads(sys.argv[2]), float); M, seed = int(sys.argv[3]), int(sys.argv[4]); thrs = [float(x) for x in sys.argv[5].split(',')]
rng = np.random.default_rng(seed); rho, P, cuts = body({'u': u})
if len(extra): extra = extra * np.sqrt(rho) / np.linalg.norm(extra, axis=1, keepdims=True); P = np.vstack([P, extra])
C = boundary(rho, P, cuts, M, rng); res = {}
for t in thrs:
    r = cegar(C, t, TL=2400, rng=rng); res[t] = r[0] + ':' + str(r[1]); print(json.dumps({'thr': t, 'res': res[t]}), flush=True)
    if r[0] == 'COL': break
print(json.dumps({'u': u, 'extra': np.round(extra, 4).tolist(), 'rho': round(float(rho), 4), 'res': res}), flush=True)
