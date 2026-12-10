# validate lensconf minnorm against scipy on random pairs
import os as _paths_os
from tempfile import gettempdir as _paths_tmp
import numpy as np, subprocess, os
from scipy.optimize import minimize
import fixed_test as ft
X = np.load((_paths_os.path.join(_paths_tmp(), 'n4_X.npy')))
E = np.loadtxt((_paths_os.path.join(_paths_tmp(), 'n4_a.edges')), ndmin=2)
conf = set((int(a),int(b)) for a,b in E[:,:2])
rng = np.random.default_rng(5)
r=ft.r; P=ft.P
def rows(y):
    A=[y.copy()]; b=[(y@y+1-r)/2]
    for p in P: A.append(y-p); b.append((y-p)@(y-p)/2)
    return np.array(A), np.array(b)
def mn(y,z):
    A1,b1=rows(y); A2,b2=rows(z); A=np.vstack([A1,-A2]); b=np.r_[b1,b2]
    best=np.inf
    for s in range(6):
        x0=rng.normal(size=4)
        res=minimize(lambda u:u@u, x0, jac=lambda u:2*u, constraints=[{'type':'ineq','fun':lambda u:A@u-b,'jac':lambda u:A}], method='SLSQP', options={'ftol':1e-14,'maxiter':500})
        if res.success and np.all(A@res.x-b>=-1e-9): best=min(best,res.x@res.x)
    return best
bad=0; n=len(X); cnt=0
lo=2-2*np.sqrt(r)
for t in range(400):
    i,j=sorted(rng.choice(n,2,replace=False)); d=np.linalg.norm(X[i]-X[j])
    if d<lo or d>=1: continue
    cnt+=1
    v=mn(X[i],X[j]); c=(i,j) in conf
    if (v<=1+1e-7)!=c: bad+=1; print('MISMATCH',i,j,d,v,c)
print('checked',cnt,'mismatches',bad)
