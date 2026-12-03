"""mech.py — anatomy of a blocker: distance of each point direction to the 10 critical directions m_xy = -(u_x + u_y)/|.| and the Petersen
structure formed (which m_xy each point is near). NUMERICAL. Usage: mech.py SOL.json"""
import sys, json, numpy as np
from itertools import combinations
D = json.load(open(sys.argv[1])); X = np.array(D['X']); U = np.array(D['U']); b = np.array(D['b'])
pairs = list(combinations(range(5), 2)); Mdir = np.array([-(U[x] + U[y]) / np.linalg.norm(U[x] + U[y]) for x, y in pairs])
c = -np.linalg.lstsq(U, b - b.mean(), rcond=None)[0]
print('apex |c| = %.4f' % np.linalg.norm(c))
for i in range(10):
    z = X[i] - c; zh = z / np.linalg.norm(z); cs = Mdir @ zh; k = int(np.argmax(cs))
    print('pt %d cell %d |x|^2 %.4f |x-c|^2 %.4f nearest m_%d%d angle %.2f deg' % (i, i % 5, (X[i] ** 2).sum(), (z ** 2).sum(), *pairs[k], np.degrees(np.arccos(min(1, cs[k])))))

