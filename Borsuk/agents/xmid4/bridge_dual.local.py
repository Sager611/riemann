"""Search one convex quadratic dual against the fixed E bridge tip."""

import json
from sys import argv

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

import polar_check as p
from check import ROOT, active_rule, canonical, dot, need, sub

Arr = NDArray[np.float64]
rho=p.Q(147,250)
q,s=canonical(tuple((*p.sphere(p.row(v)),p.Q(0)) for v in p.CHARTS),3*rho*rho)
key,sites=active_rule(s)
need(key=='c26','E cone')
_,_,_,d,_=p.payload()
heads=tuple(tuple(rho*t for t in h) for h in q)
is_ball='ball' in argv
k0=2 if is_ball else 3
centres=((p.Q(0),)*4,*(p.payload() if is_ball else (*p.payload()[:3],p.payload()[-1])),*heads)
rad=(rho*rho,)+(p.Q(1),)*(len(centres)-1)
lin=[]
bias=[]
for j in (i for i in range(1,5) if i!=k0):
    delta=sub(sites[k0],sites[j])
    lin.append(tuple(-dot(delta[:3],(x[k]-heads[0][k] for x in heads[1:])) for k in range(3))+(delta[3],))
    bias.append(delta[4])
lin.append((p.Q(0),p.Q(0),p.Q(0),p.Q(-1)))
bias.append(p.Q(1,2) if is_ball else p.Q(0))
C, Q, A, B, D=map(lambda v: np.asarray(v,dtype=float),(centres,rad,lin,bias,d))
N=len(C)


def opt(v: Arr) -> tuple[float,Arr]:
    lam,mu=v[:N],v[N:]
    u=max(float(sum(lam))-1,1e-8)
    w=2*lam@C+mu@A-2*D
    y=w/(2*u)
    val=float(D@D+lam@(Q-(C*C).sum(axis=1))+mu@B+w@y/2)
    return val,np.r_[Q-((y-C)**2).sum(axis=1),A@y+B]


def enclosing(v: Arr) -> tuple[float, Arr]:
    lam,mu=v[:N],v[N:]
    m=lam@C+mu@A/2
    adds=Q-(C*C).sum(axis=1)
    return float(m@m+lam@adds+mu@B), np.r_[2*C@m+adds,A@m+B]


seed=np.r_[np.full(N,1/N),np.zeros(len(A))]
if is_ball:
    ob=minimize(lambda v:enclosing(v)[0],seed,jac=lambda v:enclosing(v)[1],method='SLSQP',
                bounds=[(0,10)]*len(seed),constraints=[{'type':'eq','fun':lambda v:sum(v[:N])-1}],
                options={'maxiter':100,'ftol':1e-11})
else:
    seed[0]=1.4
    ob=minimize(lambda v:opt(v)[0],seed,jac=lambda v:opt(v)[1],method='SLSQP',
                bounds=[(0,10)]*len(seed),constraints=[{'type':'ineq','fun':lambda v:sum(v[:N])-1.00001}],
                options={'maxiter':180,'ftol':1e-11})
t=float(p.T*p.T)/(4 if is_ball else 1)
print(ob.success,ob.fun,'target',t,'sum',sum(ob.x[:N]),flush=True)
if ob.fun < t-1e-6:
    print([round(float(t)*100000) for t in ob.x],flush=True)
    (ROOT/'bridge_dual_seed.local.json').write_text(json.dumps(ob.x.tolist()))
if 'place' in argv:
    lam,mu=ob.x[:N],ob.x[N:]
    peak=(2*lam@C+mu@A-2*D)/(2*(sum(lam)-1))
    candidates=.99*C[-4:].copy()
    candidates[:,3]=-.001
    base=max(candidates,key=lambda x:min(A[:3]@x+B[:3]))
    left,right=0.,1.
    mid=(1+t)/2
    for _ in range(40):
        alpha=(left+right)/2
        x=(1-alpha)*base+alpha*peak
        if (x-D)@(x-D)<mid:
            left=alpha
        else:
            right=alpha
    x=(1-left)*base+left*peak
    row=[round(float(y)*10**7) for y in x]
    d=(x-D)@(x-D)
    print('bridge row /1e7',row,'d2',d,'side min',min(A@x+B),
          'unused pair d2',max(((x-C[1:])**2).sum(axis=1)), 'norm2',x@x)
