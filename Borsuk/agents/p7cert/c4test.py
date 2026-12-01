"""Time cert4 D queries on the exact and inflated cell bodies of the extremal configuration."""
import sys, json, subprocess, time, numpy as np
sys.path.insert(0, 'Borsuk/agents/p7cert')
from cellgeo import *
s = float(sys.argv[1]); deltas = [float(v) for v in sys.argv[2].split(',')]; maxb = int(sys.argv[3]) if len(sys.argv) > 3 else 2000000
P, lam, r = pos_from_edges2(family_edges(s))
M, l4, rr, o = cell_data(P, 0)
print('r', r, 'vertex D', np.sqrt(vertex_diam2(M, l4, rr)[0]))
R = np.sqrt(r)
for dl in deltas:
    # body: big ball (r + slack), balls around p_j (1 + dl)^2, halfspaces <x, p_j - p_1> <= R * 2 dl
    lines = ['1', '%d %d' % (5, 4)]
    lines.append('0 0 0 0 %.17g' % ((R + dl) ** 2))
    for j in range(1, 5): lines.append('%.17g %.17g %.17g %.17g %.17g' % (*P[j], (1 + dl) ** 2))
    for j in range(1, 5): a = P[j] - P[0]; lines.append('%.17g %.17g %.17g %.17g %.17g' % (*a, (R + dl) * 2 * dl))
    lines += ['1', 'M 0 0 0.002 %.17g %d' % (R + dl + 1e-9, maxb)]
    t0 = time.time(); out = subprocess.run(['Borsuk/agents/p7cert/cert4'], input='\n'.join(lines) + '\n', capture_output=True, text=True).stdout.strip()
    print('delta', dl, 'cert4:', out, 'time %.2f s' % (time.time() - t0), flush=True)
