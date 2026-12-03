import sys, itertools, math, subprocess; sys.path.insert(0, 'Borsuk/agents/open3')
import numpy as np
import levels
rng = np.random.default_rng(int(sys.argv[1])); n = int(sys.argv[2]); TMAX = float(sys.argv[3]); L = 3
best = []
for it in range(40000):
    thT = np.sort(rng.uniform(0.0, TMAX, L)); thA = np.sort(rng.uniform(0.0, TMAX, L))
    W, selfok = levels.system(n, list(thT), list(thA))
    if selfok < 0: continue
    s, cyc = levels.best_slack(W, L)
    if s > 0: best.append((s, thT.round(3).tolist(), thA.round(3).tolist()))
best.sort(reverse=True); print(len(best), 'feasible', flush=True)
for b in best[:2]:
    W, selfok = levels.system(n, b[1], b[2]); x = levels.solve_x(W, L, b[0] / 2); rr = np.exp(x - x[0])
    print('slack %.5f thT %s thA %s rho ratios %s' % (b[0], b[1], b[2], np.round(rr, 5).tolist()), flush=True)
    for scale in (0.6, 0.8, 1.0, 1.3):
        rho = ','.join(str(round(scale * v, 6)) for v in rr)
        out = subprocess.run([sys.executable, 'Borsuk/agents/open3b/levels_far.py', '0.999', '0.22', str(n), '3', ','.join(map(str, b[1])), ','.join(map(str, b[2])), rho, '0,17,41'], capture_output=True, text=True)
        print('   scale', scale, '|', (out.stdout + out.stderr[-300:]).replace(chr(10), ' | ')[:360], flush=True)
