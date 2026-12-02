"""alignscan.py — the explicit contact-determined fan F_al(P) (regular simplex fan, apex o, Procrustes-aligned: u_a -> p_a/|p_a|,
Q = polar factor of sum_a p̂_a u_aᵀ) on fat DRq (agent low5). NUMERICAL. Mode 'walk': Metropolis walk (uniform target) over DRq with
d >= d0, value every THIN steps; mode 'climb': hill climb maximising the value. Prints max found and saves the worst configuration.
Usage: alignscan.py START.json r d0 mode steps seed OUT.json [THIN=10] [SIG=0.02]"""
import numpy as np, sys, json, time
sys.path.insert(0, '.')
import frontier; frontier.REGION = 'DRq'
from geom5 import simplex_dirs, fan_cells, bary0
from fd import cells_diam2
START, r, d0, MODE, STEPS, SEED, OUT = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4], int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
THIN = int(sys.argv[8]) if len(sys.argv) > 8 else 10; SIG = float(sys.argv[9]) if len(sys.argv) > 9 else 0.02
rng = np.random.default_rng(SEED); R = np.sqrt(r); U5 = simplex_dirs(); U5n = U5 / np.linalg.norm(U5, axis=1, keepdims=True)
def F_al(P, strong=False):
    ph = P / np.linalg.norm(P, axis=1, keepdims=True); U, S, Vt = np.linalg.svd(ph.T @ U5n); Q = U @ Vt
    w, _, _ = cells_diam2(P, r, fan_cells(U5 @ Q.T), None, nstart=(32 if strong else 8), iters=(40 if strong else 20), seed=(23 if strong else 5))
    return float(np.where(w < 0, 0, w).max())
def ok(P):
    Q = ((P[:, None] - P[None]) ** 2).sum(2)
    return Q.max() <= 1 and bary0(P).min() > 0 and frontier.in_DRp(P, r) and frontier.dist_boundary(P) >= d0
P = frontier.project(np.array(json.load(open(START))['P']), R); assert ok(P), 'start infeasible'
t0 = time.time(); v = F_al(P); best = (v, P.copy()); acc = 0; vals = []
for s in range(STEPS):
    if MODE == 'walk':
        for _ in range(THIN):
            Pn = frontier.project(P + SIG * rng.normal(size=P.shape), R)
            if ok(Pn): P = Pn; acc += 1
        v = F_al(P); vals.append(v)
        if v > best[0]: best = (v, P.copy())
    else:
        Pn = frontier.project(best[1] + SIG * rng.normal(size=P.shape), R)
        if not ok(Pn): SIG = max(SIG * 0.95, 2e-3); continue
        v = F_al(Pn)
        if v > best[0]: best = (v, Pn.copy()); SIG = min(SIG * 1.2, 0.04)
        else: SIG = max(SIG * 0.97, 2e-3)
    if (s + 1) % 50 == 0: print(json.dumps({'step': s + 1, 'max': round(best[0], 5), 'sec': round(time.time() - t0)}), flush=True)
vs = F_al(best[1], strong=True)
json.dump({'r': r, 'P': best[1].tolist(), 'note': f'alignscan {MODE} worst: F_al fast {best[0]:.5f} strong {vs:.5f}'}, open(OUT, 'w'))
out = {'start': START, 'r': r, 'd0': d0, 'mode': MODE, 'max_fast': round(best[0], 5), 'max_strong': round(vs, 5), 'd_worst': round(frontier.dist_boundary(best[1]), 4), 'lam_worst': np.round(bary0(best[1]), 4).tolist(), 'sec': round(time.time() - t0)}
if vals: out['walk_quantiles'] = [round(float(q), 4) for q in np.quantile(vals, [0.5, 0.9, 0.99])]
print(json.dumps(out))
