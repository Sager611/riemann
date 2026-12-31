"""Fit only k shape coefficients, one angle, 4 independent offsets."""
from pathlib import Path
from math import cos,sin
import sys
import numpy as np
from scipy.optimize import minimize
from affine import A,read,measure
from align import planar

basis=np.loadtxt("family.tsv").reshape(4,5,4)

def matrix(z:A)->tuple[A,A,A]:
    t=z[0]
    h=np.array([[cos(t),-sin(t)],[sin(t),cos(t)]])
    dim=len(z)-5
    b=basis[0].copy()
    if dim:b+=np.einsum("i,ijk->jk",z[5:],basis[1:1+dim])
    b[:,2:4]=b[:,2:4]@h.T
    return np.column_stack((b,np.r_[z[1:5],0.])),h,b

def chain(grad:A,h:A,b:A,dim:int)->A:
    dt=grad[:,3]@b[:,2]-grad[:,2]@b[:,3]
    g=grad[:,:4].copy()
    g[:,2:4]=g[:,2:4]@h
    return np.r_[dt,grad[:4,4],np.einsum("ij,kij->k",g,basis[1:1+dim])]

def fit(x:A,y:A,start:A,dim:int)->A:
    def fun(z:A)->tuple[float,A]:
        w,h,b=matrix(z)
        scores=x@w.T*48
        scores-=scores.max(axis=1,keepdims=True)
        p=np.exp(scores)
        mass=p.sum(axis=1)
        loss=float((np.log(mass)-(scores*y).sum(axis=1)).mean())
        grad=48*(p/mass[:,None]-y).T@x/len(x)
        return loss,chain(grad,h,b,dim)
    ans=minimize(fun,start,method="L-BFGS-B",jac=True,options={"maxiter":40},bounds=[(None,None)]*5+[(-.45,.45)]*dim)
    return ans.x

def improve(x:A,start:A,dim:int,target:float)->A:
    w,_,_=matrix(start)
    scores=x@w.T
    gap=scores.max(axis=1)[:,None]-scores
    pairs=[]
    for c in range(5):
        ix=np.flatnonzero(gap[:,c]<.055)
        a=x[ix,:4];norm=(a*a).sum(axis=1)
        for k in range(0,len(ix),128):
            d=norm[k:k+128,None]+norm-2*(a[k:k+128]@a.T)
            left,right=np.nonzero(d>3*target*target)
            take=k+left<right
            if take.any():
                u=ix[k+left[take]];v=ix[right[take]]
                miss=gap[u,c]+gap[v,c]
                mask=miss<.055
                if mask.any():pairs.append(np.column_stack((u[mask],v[mask],np.full(mask.sum(),c))))
    if not pairs:return start
    pool=np.concatenate(pairs)
    if len(pool)>40000:
        pool=pool[np.random.default_rng(16).choice(len(pool),40000,replace=False)]
    left,right,cls=pool.T
    def fun(z:A)->tuple[float,A]:
        w,h,b=matrix(z)
        s=x@w.T
        best=s.argmax(axis=1)
        alt=np.argpartition(s,-2,axis=1)[:,-2]
        l=np.where(best[left]==cls,alt[left],best[left])
        r=np.where(best[right]==cls,alt[right],best[right])
        sl=s[left,cls]-s[left,l]
        sr=s[right,cls]-s[right,r]
        a=np.where(sl<=sr,left,right)
        j=np.where(sl<=sr,l,r)
        res=np.maximum(0,np.minimum(sl,sr)+.002)
        out=np.zeros_like(s)
        np.add.at(out,(a,cls),res)
        np.add.at(out,(a,j),-res)
        diff=z-start
        return float(.5*(res@res+.0001*(diff@diff))),chain(out.T@x,h,b,dim)+.0001*diff
    return minimize(fun,start,method="L-BFGS-B",jac=True,options={"maxiter":90},bounds=[(None,None)]*5+[(-.45,.45)]*dim).x

def trial(row:str)->None:
    name,g,flip,*rest=row.split()
    params=np.array(rest,dtype=np.float64)
    root=Path(".") if Path("data",name+".gz").exists() else Path("../borsukcomplete4")
    x,_=read(root,name)
    scores=np.loadtxt(f"scores/{name}.txt")
    labels=(x@scores.T).argmax(axis=1)
    x[:,:2]=x[:,:2]@planar[int(g)]
    x[:,3]*=int(flip)
    init=np.r_[int(flip)*params[0],params[4:8]-params[8],params[1:4]]
    w,_,_=matrix(init)
    orig=np.zeros((5,5))
    np.add.at(orig,(labels,(x@w.T).argmax(axis=1)),1)
    from scipy.optimize import linear_sum_assignment
    _,dest=linear_sum_assignment(-orig)
    y=np.eye(5)[dest[labels]]
    prev=None
    for d in range(4):
        z=fit(x,y,init[:5+d],d)
        def ratio(z:A)->float:
            w,_,_=matrix(z)
            return measure(x,(x@w.T).argmax(axis=1))[0]
        best=ratio(z)
        if prev is not None and prev[0]<best:
            best=prev[0];z=np.r_[prev[1],0.]
        for t in (.942,.9483):
            if best<.943:break
            new=improve(x,z,d,t)
            upper=ratio(new)
            if upper<best:best=upper;z=new
        print(name,d+5,g,flip,best,*z,flush=True)
        prev=(best,z.copy())

if __name__=="__main__":
    for row in Path("starts.tsv").read_text().splitlines():
        if len(sys.argv)==1 or row.split()[0] in sys.argv[1:]:trial(row)
