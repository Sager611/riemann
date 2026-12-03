import sys, json, os, numpy as np
sys.path.insert(0, 'Borsuk/agents/low5'); import frontier
for f in sys.argv[1:]:
    D = json.load(open(f)); P = np.array(D['P']); r = D['r']
    d = frontier.dist_boundary(P); snap = (r - d * d >= 0.369 and d < 0.0054) or (r - d * d >= 0.37 and d < 0.0139)
    t4 = (r > 77 / 208) and not frontier.in_DRp(P, r)
    print(os.path.basename(f), 'r %.5f d %.4f eta_min %.4f SNAP %s T4h-cover %s r>=r_B %s -> %s' % (r, d, frontier.eta(P).min(), snap, t4, r >= 3256431 / 8695552, 'IN R5' if (not snap and not t4 and 0.301 < r < 3256431 / 8695552) else 'not in R5'))

