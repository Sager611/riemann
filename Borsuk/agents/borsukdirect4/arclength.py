"""Same-pair-list finite sector test with independent offsets at each sampled angle."""
from itertools import permutations
from math import atan2,acos,hypot,pi
from block import A,Model,N,RADII,triangle,rotate
import numpy as np
from scipy.optimize import minimize

def cycles()->A:
    rows=[]
    for k in range(2,6):
        for arc in permutations(range(5),k):
            if arc[0]!=min(arc):continue
            for mask in range(1<<k):
                coef=np.zeros((10,5))
                for i,col in enumerate(arc):
                    a=2*col+((mask>>i)&1)
                    coef[a,col]=1
                    coef[a,arc[(i+1)%k]]=-1
                rows.append(coef.ravel())
    return np.array(rows)
CYC=cycles()
def interval(x:A)->tuple[float,float,float]:
    planar=N.copy();planar[:,2:]=0
    z=CYC@(x@planar.T).ravel()
    c=CYC@(x@(N-planar).T).ravel()
    s=CYC@(x@(rotate(pi/2)-planar).T).ravel()
    lo,hi=-2*pi,2*pi
    for a,b,d in zip(z,c,s,strict=True):
        h=hypot(b,d)
        if a>=h:continue
        if a+b< -1.e-9 or h<=0:return 0.,0.,float((z+c).min())
        w=acos(max(-1.,min(1.,-a/h)))
        mid=atan2(d,b)
        lo=max(lo,mid-w);hi=min(hi,mid+w)
    return 180*lo/pi,180*hi/pi,float((z+c).min())

def optimise(r:float,p:A,phases:A,seed:int)->tuple[float,float,A]:
    base=Model(r,p,[N])
    n=40+4*len(phases)+1
    H=np.zeros((40*len(phases),n))
    for j,t in enumerate(phases):
        w=Model(r,p,[rotate(t)]).h
        H[j*40:j*40+40,:40]=w[:,:40]
        H[j*40:j*40+40,40+4*j:44+4*j]=w[:,40:44]
    rng=np.random.default_rng(seed)
    z=np.zeros(n);z[:40]=rng.normal(size=40)*.175
    z[-1]=.5
    def fun(z:A)->A:
        v=base.eval(np.r_[z[:44],z[-1]])[0]
        return np.r_[v[:-40],H@z-1.e-5]
    def jac(z:A)->A:
        w=base.eval(np.r_[z[:44],z[-1]])[1][:-40]
        J=np.zeros((len(w),n))
        J[:,:40]=w[:,:40];J[:,-1]=w[:,-1]
        return np.vstack((J,H))
    grad=np.zeros(n);grad[-1]=-1
    res=minimize(lambda v:-v[-1],z,jac=lambda v:grad,method="SLSQP",
                 constraints={"type":"ineq","fun":fun,"jac":jac},
                 options={"maxiter":200,"ftol":2.e-10})
    return float(res.x[-1]),float(fun(res.x).min()),res.x

if __name__=="__main__":
    for code,ex in [(333,0),(322,1)]:
        r=RADII[code]
        for width in (20,45,90,180):
            best=0.
            for j in range(3):
                grid=np.linspace(-width/2,width/2,5)*pi/180
                d,h,z=optimise(r,triangle(r,bool(ex)),grid,j+21)
                lo,hi,margin=interval(z[:40].reshape(-1,4))
                print(code,width,j,d,h,lo,hi,margin,flush=True)
                if h>=-1.e-7 and d>best:
                    best=d
                    np.savetxt(f"work/{code}-{width}.span",z,fmt="%.16g")
                if d>.9999999 and h>=-1.e-7:break
