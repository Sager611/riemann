import numpy as np, sys
from fractions import Fraction as F
rows=[]
for line in open(sys.argv[1]):
    line=line.split('#')[0].strip()
    if not line: continue
    t=[float(F(s)) for s in line.split()]
    rows.append([t[2*i]+t[2*i+1]*np.sqrt(3) for i in range(4)])
X=np.array(rows); np.save(sys.argv[2], X)
print(X.shape, 'max |x|^2', (X*X).sum(1).max(), 'contacts', X[:3].round(4))
D=np.sqrt(((X[:,None]-X[None])**2).sum(-1)); print('max dist', D.max(), 'unit pairs', int((np.abs(D-1)<1e-9).sum()//2))
