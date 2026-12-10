# anal_col.py W.npy : colour W (kissat), print class structure in w-coordinates (mu barycentric, nu = sqrt2*(x3,x4))
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
from shutil import which as _paths_which
import numpy as np, sys, subprocess, os
import fixed_test as ft
W = np.load(sys.argv[1]); n=len(W)
E = ft.conflicts(W, 'anal')[:,:2].astype(np.int64)
cnf=(_paths_os.path.join(_paths_tmp(), 'n4_anal.cnf'))
with open(cnf,'w') as f:
    f.write(f'p cnf {5*n} {n+5*len(E)+3}\n')
    for i in range(n): f.write(' '.join(str(5*i+c+1) for c in range(5))+' 0\n')
    for c in range(5):
        a = -(5*E[:,0]+c+1); b = -(5*E[:,1]+c+1)
        np.savetxt(f, np.c_[a,b,np.zeros(len(E),dtype=np.int64)], fmt='%d')
    for k in range(3): f.write(f'{5*k+k+1} 0\n')
del E
KISSAT=os.path.join(os.path.dirname(os.path.abspath(__file__)),(_paths_os.environ.get('KISSAT', _paths_which('kissat') or 'kissat')))
out=subprocess.run([KISSAT,'-q',cnf],capture_output=True,text=True).stdout
lits=[int(t) for line in out.splitlines() if line.startswith('v') for t in line.split()[1:]]
pos=set(l for l in lits if l>0)
col=np.array([next(c for c in range(5) if 5*i+c+1 in pos) for i in range(n)])
np.save(sys.argv[1].replace('.npy','_col.npy'), col)
P=ft.P; R=ft.R
A=np.array([[P[0,0],P[1,0],P[2,0]],[P[0,1],P[1,1],P[2,1]],[1,1,1]])
mu=np.linalg.solve(A, np.vstack([W[:,0],W[:,1],np.ones(n)])).T
nu=np.sqrt(2)*W[:,2:]
ang=np.degrees(np.arctan2(nu[:,1],nu[:,0]))%360
s2=np.sum(W*W,1)
print('n',n)
for c in range(5):
    idx=col==c
    print(f'class {c+1}: {idx.sum()} pts; argmax mu', np.bincount(np.argmax(mu[idx],1),minlength=3),
          '| nu-angle hist (|nu|>0.3, 45deg bins)', np.histogram(ang[idx & (np.linalg.norm(nu,axis=1)>0.3)],bins=8,range=(0,360))[0],
          '| sphere', int(np.sum(np.abs(s2[idx]-ft.r)<1e-9)))
