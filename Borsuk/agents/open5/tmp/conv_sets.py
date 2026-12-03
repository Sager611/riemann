import json, sys, numpy as np, math
from fractions import Fraction as F
s3 = math.sqrt(3)
d = json.load(open('Borsuk/agents/cex4/out/tstar_r333_cert.json'))
pts = eval(d['points']) if isinstance(d['points'], str) else d['points']
X = np.array([[float(F(a)) + float(F(b)) * s3 for a, b in p] for p in pts])
c = X.mean(0)
print('cex4 crux set', X.shape, 'max |x|^2 about origin', (X**2).sum(1).max(), 'diam', np.sqrt(((X[:,None]-X[None])**2).sum(2)).max())
np.save('Borsuk/agents/open5/tmp/cex4_tstar.npy', X)
for f in ['polar_reg_0.3689', 'polar_reg5-0.02_0.372', 'polar_short_0.368']:
    D = json.load(open('Borsuk/agents/ub38/sets/%s.json' % f)); Y = np.array(D['points_float'], float)
    C = np.array(D['contacts'], float) if 'contacts' in D else np.zeros((0, 4))
    Z = np.vstack([C, Y]) if len(C) and not np.allclose(Y[:len(C)], C) else Y
    print(f, Z.shape, 'max|x|^2', (Z**2).sum(1).max(), 'diam', np.sqrt(((Z[:,None]-Z[None])**2).sum(2)).max())
    np.save('Borsuk/agents/open5/tmp/ub38_%s.npy' % f, Z)
