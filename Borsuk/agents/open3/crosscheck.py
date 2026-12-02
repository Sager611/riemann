import sys, numpy as np, math
from fractions import Fraction as F
sys.path.insert(0, 'Borsuk/agents/crux'); sys.path.insert(0, 'Borsuk/agents/open3')
from crux_geo import tri2_ok, graph
from tri2_exact import tri2_report
X = []
for line in open('Borsuk/agents/open3/cex_points.txt'):
    if line.startswith('#'): continue
    tok = line.split('#')[0].split()
    v = [float(F(tok[2*i])) + float(F(tok[2*i+1])) * math.sqrt(3) for i in range(4)]
    X.append(v)
X = np.array(X)
A, D2 = graph(X)
print('n', len(X), 'edges', A.sum() // 2, 'max d2-1', (D2 - 1).max(), 'max |x|^2-1/3', (np.sum(X**2,1) - 1/3).max())
print('crux tri2_ok (True = TRI2 works):', tri2_ok(X, A))
r = tri2_report(X); print('open3 interval margins min:', min(v[1] for v in r.values()))
