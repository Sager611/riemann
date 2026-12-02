"""fanpilot.py — unbiased estimate of the number of leaves of the fancert5 box tree (agent low5). For uniform random points of the
64 charts, descend the tree (same splitting rule: halve the first largest half-width) until the box containing the point is a leaf;
E[1/volume] over points = number of leaves (each leaf of relative volume v is hit with probability v). Usage: fanpilot.py CONF.json N seed"""
import numpy as np, sys, json, time
sys.argv = [sys.argv[0], sys.argv[1], '/dev/null', '1', '0', '0-0'] + sys.argv[2:]
src = open('fancert5.py').read().split('t0 = time.time(); leaves = []')[0]
exec(src)
N = int(sys.argv[6]); rng = np.random.default_rng(int(sys.argv[7])); t0 = time.time(); inv = []; depths = []
for s in range(N):
    comp = int(rng.integers(2)); ch = int(rng.integers(32)); fL = ch // 8; fR = (ch % 8) % 4; sR = 1.0 if (ch % 8) < 4 else -1.0
    pt = rng.uniform(-1, 1, 6); cen = np.zeros(6); hw = np.ones(6); depth = 0; cachel = []
    while True:
        Q = Qmat(comp, fL, cen[:3], fR, sR, cen[3:]); rho = np.sqrt((hw[:3] ** 2).sum()) + np.sqrt((hw[3:] ** 2).sum())
        hit = any(pair_ok(x, y, i, Q, rho) for (i, x, y) in cachel[-10:])
        if not hit:
            bp = robust_pair(Q, rho)
            if bp is not None:
                cachel.append((bp[1], bp[2], bp[3])); hit = pair_ok(bp[2], bp[3], bp[1], Q, rho)
        if hit or hw.max() < 1e-4: break
        k = int(np.argmax(hw)); hw = hw.copy(); hw[k] /= 2; cen = cen.copy(); cen[k] += hw[k] if pt[k] > cen[k] else -hw[k]; depth += 1
    v = float(np.prod(hw)); inv.append(1 / v); depths.append(depth)
    if (s + 1) % 10 == 0:
        est = 64 * np.mean(inv)
        print(json.dumps({'samples': s + 1, 'est_leaves_total': float('%.3e' % est), 'median_depth': float(np.median(depths)), 'max_depth': int(max(depths)), 'sec': round(time.time() - t0)}), flush=True)
print(json.dumps({'final': True, 'samples': N, 'est_leaves_total': float('%.3e' % (64 * np.mean(inv))), 'depth_hist': np.bincount(depths).tolist(), 'sec': round(time.time() - t0)}))
