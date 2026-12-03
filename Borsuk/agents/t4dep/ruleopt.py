"""ruleopt.py (agent t4dep): NUMERICAL contact-frame PD rule optimization (minimax over several configurations), multistart.
Usage: ruleopt.py CFG.json NSTART ITERS OUT.npy [seed]   CFG.json: {"svs": [[s01..s23], ...]} (defects of the configurations)
Output OUT.npy: K x 6 (contact-frame sites c0 c1 c2 beta b, colour), normalized and dyadic (2^-30)."""
import sys, json, time, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from pdcf import *
cfgj = json.load(open(sys.argv[1])); svs = [np.array(s, float) for s in cfgj['svs']]
NS = int(sys.argv[2]); IT = int(sys.argv[3]); OUT = sys.argv[4]; rng = np.random.default_rng(int(sys.argv[5]) if len(sys.argv) > 5 else 0)
cfgs = make_cfgs(svs); X0 = cfgs[0][0]; R0 = np.sqrt(cfgs[0][1])
def init(kind):
    th = np.zeros((5, 5))
    if kind == 't4':
        C = rng.uniform(-0.26, -0.18); lam = rng.uniform(2, 6); th[0] = [0, 0, 0, -lam, lam * C]
        for i in range(4): th[1 + i, :3] = X0[i] / R0
        th[:, :4] += 0.05 * rng.normal(size=(5, 4))
    else:
        s = rng.choice([-1, 1]); T = X0 / R0; V = np.array([np.r_[0, 0, 0, s]] + [np.r_[np.sqrt(15) / 4 * T[a], -s / 4] for a in range(4)])
        ang = rng.uniform(0, 0.4); Ax = rng.normal(size=3); Ax /= np.linalg.norm(Ax)
        K3 = np.array([[0, -Ax[2], Ax[1]], [Ax[2], 0, -Ax[0]], [-Ax[1], Ax[0], 0]]); Rot = np.eye(3) + np.sin(ang) * K3 + (1 - np.cos(ang)) * K3 @ K3
        V[:, :3] = V[:, :3] @ Rot.T; th[:, :4] = V; th[:, 4] = 0.05 * rng.normal(size=5)
    return sites_from_geom(th, X0)
init_file = cfgj.get('init')
best = (9, None)
for k in range(NS):
    if init_file and k == 0: S = np.load(init_file)[:, :5]
    else: S = init(['t4', 'polefan'][k % 2])
    col = list(range(5)); t0 = time.time()
    S2, val, vals = slp_multi(S, col, cfgs, IT, log=False)
    S3 = dyadic(normalize(S2)); v3, vals3, _ = evaluate_multi(S3, col, cfgs, starts(48, 3))
    print(k, 'val', round(val, 6), 'rounded', round(v3, 6), np.round(vals3, 5).tolist(), round(time.time() - t0, 1), flush=True)
    if v3 < best[0]: best = (v3, S3)
print('BEST', best[0]); np.save(OUT, np.c_[best[1], np.arange(5)])
