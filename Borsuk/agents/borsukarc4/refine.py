"""Two bounded far-pair passes for multiclass affine separators."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize
from affine import A,read,measure,cases

def improve(x:A,w:A,target:float,attempt:int)->A:
    z=x@w.T
    gap=z.max(axis=1)[:,None]-z
    gather=[]
    for c in range(5):
        ix=np.flatnonzero(gap[:,c]<.20)
        a=x[ix,:4]
        norm=(a*a).sum(axis=1)
        for k in range(0,len(ix),128):
            d=norm[k:k+128,None]+norm-2*(a[k:k+128]@a.T)
            left,right=np.nonzero(d>3*target*target)
            take=k+left<right
            if take.any():
                u=ix[k+left[take]];v=ix[right[take]]
                miss=gap[u,c]+gap[v,c]
                mask=miss<.06
                if mask.any():gather.append(np.column_stack((u[mask],v[mask],np.full(mask.sum(),c))))
    if not gather:return w
    pairs=np.concatenate(gather)
    if len(pairs)>50000:
        rng=np.random.default_rng(42+attempt)
        pairs=pairs[rng.choice(len(pairs),50000,replace=False)]
    left,right,cls=pairs.T
    idx=np.arange(len(x))
    def fun(flat:A)->tuple[float,A]:
        weights=flat.reshape(5,5)
        z=x@weights.T
        best=z.argmax(axis=1)
        top=z[idx,best]
        runner=np.argpartition(z,-2,axis=1)[:,-2]
        l=np.where(best[left]==cls,runner[left],best[left])
        r=np.where(best[right]==cls,runner[right],best[right])
        sl=z[left,cls]-z[left,l]
        sr=z[right,cls]-z[right,r]
        choose=sl<=sr
        a=np.where(choose,left,right)
        b=np.where(choose,l,r)
        residual=np.maximum(0,np.minimum(sl,sr)+.002)
        diff=weights-w
        out=np.zeros_like(z)
        np.add.at(out,(a,cls),residual)
        np.add.at(out,(a,b),-residual)
        return .5*float(residual@residual+1.e-3*(diff*diff).sum()),(out.T@x+.001*diff).ravel()
    return minimize(fun,w.ravel(),method="L-BFGS-B",jac=True,options={"maxiter":100}).x.reshape(5,5)

def trial(name:str,root:Path)->None:
    x,_=read(root,name)
    w=np.loadtxt(f"work/{name}.init")
    w=w-w.mean(axis=0)
    w/=np.linalg.norm(w)
    best=measure(x,(x@w.T).argmax(axis=1))[0]
    keeper=w.copy()
    steps=[best]
    for i,t in enumerate((.943,.947)):
        if best<.9484:break
        w=improve(x,w,t,i)
        new=measure(x,(x@w.T).argmax(axis=1))[0]
        if new<best:keeper=w.copy();best=new
        steps.append(new)
    np.savetxt(f"scores/{name}.txt",np.rint(keeper*10**10).astype(np.int64),fmt="%d")
    print(name,*steps,flush=True)

if __name__=="__main__":
    Path("scores").mkdir(exist_ok=True)
    if len(sys.argv)==1:
        for key in cases():
            for seed in (191,747):trial(f"{key}-{seed}",Path("."))
    else:
        for key in sys.argv[1:]:trial(key,Path("../borsukcomplete4"))
