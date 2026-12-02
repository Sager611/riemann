"""Primal goodness of a stretched simplex: random points (Dirichlet mixtures of the 11 vertices) -> max cell diameter (agent dr5; numerical).
Usage: simplex_primal.py A B BETA KAP N SEED"""
import sys, subprocess, numpy as np
sys.path.insert(0, 'Borsuk/agents/dr5')
from dr5lib import PR
A, B, BETA, KAP = map(float, sys.argv[1:5]); N, SEED = int(sys.argv[5]), int(sys.argv[6])
verts = np.array([np.zeros(10), A * np.eye(10)[0]] + [B * np.eye(10)[k] for k in range(1, 10)])
def W(s):
    D = np.zeros(5)
    for k, (p, q) in enumerate(PR): D[p] += s[k]; D[q] += s[k]
    w = BETA * D; w[0] += KAP * s[0]; w[1] += KAP * s[0]; return w
rng = np.random.default_rng(SEED)
p = subprocess.Popen(['Borsuk/agents/dr5/bin/celldiam'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
p.stdin.write('1000000000 0 10\n')
res = []
for t in range(N):
    al = rng.dirichlet(np.full(11, 0.3)); al[0] *= rng.uniform(0, 0.3); al /= al.sum()   # mostly near the outer facet
    s = al @ verts; w = W(s)
    p.stdin.write(' '.join('%.12f' % v for v in s) + ' ' + ' '.join('%.12f' % v for v in w) + '\n'); p.stdin.flush()
    out = p.stdout.readline().split()
    if out[0] == 'nan': continue
    res.append((float(out[0]), s))
res.sort(key=lambda u: -u[0])
print('A', A, 'B', B, 'beta', BETA, 'kap', KAP, 'max diam over', len(res), 'points: %.4f' % res[0][0], 'q90 %.4f' % np.quantile([r_[0] for r_ in res], .9))
for v, s in res[:5]: print(round(v, 4), np.round(s, 3).tolist())

