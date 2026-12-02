"""genpow.py — best GENERAL 5-cell power diagram (any 5 affine functionals f_a = <x, v_a> + c_a; cell a = argmax f) for one
configuration (agent low5). NUMERICAL. Contains the contact power diagrams (v_a = p_a) and all simplex fans with any directions and
apex. Starts: best regular fan (fanopt), contact power diagram (w = 0), farthest-contact fan (v_a = -p_a), random.
Usage: genpow.py CONF.json NRESTART MAXFEV seed"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
from fd import cells_diam2
from scipy.optimize import minimize
J = json.load(open(sys.argv[1])); P = np.array(J['P']); r = float(J['r']); NRS = int(sys.argv[2]); MF = int(sys.argv[3])
rng = np.random.default_rng(int(sys.argv[4])); t0 = time.time()
def cells(V, c):
    Hs = []
    for i in range(5):
        A = np.array([V[j] - V[i] for j in range(5) if j != i]); b = np.array([c[i] - c[j] for j in range(5) if j != i]); Hs.append((A, b))
    return Hs
dirs = [[] for _ in range(5)]
def F(z, final=False):
    V = np.vstack([np.zeros(4), z[:16].reshape(4, 4)]); c = np.r_[0.0, z[16:20]]
    k = 4; U0 = np.zeros((5, k, 4))
    for i in range(5):
        for j, u in enumerate(dirs[i][-k:]): U0[i, j] = u
    wd, xp, xm = cells_diam2(P, r, cells(V, c), U0, nstart=(32 if final else 6), iters=(40 if final else 18), seed=(23 if final else 5))
    wd = np.where(wd < 0, 0, wd)
    for i in range(5):
        v = xp[i] - xm[i]; nv = np.linalg.norm(v)
        if nv > 0.85: dirs[i].append(v / nv)
    return float(wd.max())
def enc(V, c):  # normalise: v_0 = 0, c_0 = 0
    V = np.asarray(V, float) - V[0]; c = np.asarray(c, float) - c[0]; s = np.abs(V).max(); return np.r_[(V[1:] / s).ravel(), c[1:] / s]
E5 = np.eye(5) - 0.2; Uu, S_, _ = np.linalg.svd(E5); V5 = Uu[:, :4] * S_[:4]; V5 /= np.linalg.norm(V5, axis=1, keepdims=True)
starts = [('contact_cells', enc(P, np.zeros(5))), ('farthest', enc(-P, np.zeros(5)))]
if 'Q' in J: starts.append(('fan', enc(V5 @ np.array(J['Q']).T, -(V5 @ np.array(J['Q']).T) @ np.array(J.get('a', np.zeros(4))))))
for k in range(NRS):
    Q = np.linalg.qr(rng.normal(size=(4, 4)))[0]; starts.append(('rand_fan', enc(V5 @ Q.T, np.zeros(5)) + rng.normal(scale=0.02, size=20)))
res_all = []
for name, z0 in starts:
    f0 = F(z0)
    res = minimize(F, z0, method='Nelder-Mead', options={'maxfev': MF, 'xatol': 1e-6, 'fatol': 1e-7, 'adaptive': True})
    res_all.append((F(res.x, final=True), name, round(f0, 5), res.x))
    print(json.dumps({'start': name, 'f0': round(f0, 5), 'best_final': round(res_all[-1][0], 5), 'sec': round(time.time() - t0)}), flush=True)
res_all.sort(key=lambda t: t[0]); b = res_all[0]
print(json.dumps({'conf': sys.argv[1], 'r': r, 'best': round(b[0], 5), 'from': b[1], 'z': [round(float(t), 6) for t in b[3]], 'sec': round(time.time() - t0)}))
