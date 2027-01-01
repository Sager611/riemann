"""Adversarial extremal pairs, contact frame fixed or variable. Unit diameter."""
from math import pi,acos,cos,sin,sqrt
import numpy as np
from scipy.optimize import minimize
from numpy.typing import NDArray
A=NDArray[np.float64]
T=.9999
R=[.322,.3277,.331,1/3]
def contacts(r:float,x:float,y:float)->A:
    return sqrt(r)*np.array([[1.,0.],[cos(x),sin(x)],[cos(y),-sin(y)]])
def study(r:float,ex:int,g:float,mode:int,starts:int=18)->tuple[float,A]:
    rng=np.random.default_rng(42)
    a=acos(1-1/(2*r))
    b=2*pi-2*a
    # ex=0 equilateral; 1 or 2 extreme (owner at apex or not); 3 variable
    ang=[(2*pi/3,2*pi/3),(a,a),(a,b),(a,a)][ex]
    def cons(z:A)->A:
        x,y,u,v,h,k,t,s=z
        p=contacts(r,t,s)
        X=np.array([[x,y],[u,v]])
        norm=np.array([x*x+y*y+h*h,u*u+v*v+k*k])
        tests=[r-norm, (1-r-norm[:,None]+2*X@p.T).ravel(),np.array([t+s-2*pi+a])]
        if mode!=1:tests.append((X@(p[0]-p[1:]).T).ravel())
        return np.concatenate(tests)
    def val(z:A)->float:
        x,y,u,v,h,k,_,_=z
        d=(x-u)**2+(y-v)**2+h*h+k*k
        return d+2*h*k if mode==0 else (d-T*T)/(2*h*k)
    best=-1e9
    opt=np.zeros(8)
    ab=[(b,a)]*2 if ex==3 else [(v,v) for v in ang]
    bounds=[(-.58,.58)]*4+([(0.,g),(0.,sqrt(r))] if mode==0 else [(g,sqrt(r))]*2)+ab
    for j in range(starts):
        z0=np.r_[rng.uniform(-.35,.35,4),g,.42,ang]
        if j==0:z0[:4]=[.18,.27,.15,-.26]
        elif j==1:z0[:4]=[.42,.09,-.36,0.]
        res=minimize(lambda z:-val(z),z0,bounds=bounds,constraints={"type":"ineq","fun":cons},method="SLSQP",options={"ftol":1.e-11,"maxiter":120})
        if min(cons(res.x))>=-1.e-7 and val(res.x)>best:best=val(res.x);opt=res.x
    return (sqrt(best) if mode==0 else acos(np.clip(best,-1.,1.))*180/pi),opt

if __name__=="__main__":
    for r in R:
        for ex in [0,1,2,3]:
            for g in [.18,.21,.24,.27,.30]:
                d,x=study(r,ex,g,0,6)
                f,y=study(r,ex,g,1,6)
                u,z=study(r,ex,g,2,6)
                print("%.7f %d %.3f %.8f %.5f %.5f %.5f"%(r,ex,g,d,f,u,2*f+u),*["%.5f"%v for row in (x,y,z) for v in row],flush=True)
