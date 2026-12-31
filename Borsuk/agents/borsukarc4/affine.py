"""Sample-dependent affine classifier, not a contact-only power diagram."""
import gzip
from pathlib import Path
import sys
import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize
from core import cases

A=NDArray[np.float64]
I=NDArray[np.int64]

def read(root:Path,stem:str)->tuple[A,I]:
    base=root/"data"
    x=np.fromstring(gzip.decompress((base/(stem+".gz")).read_bytes()),dtype=np.float64,sep=" ").reshape(-1,4)/1.e8
    lab=(base/(stem+"-16384.col")).read_text().strip()
    return np.column_stack((x,np.ones(len(x)))),np.array(list(map(int,lab)),dtype=np.int64)

def learn(x:A,y:I)->A:
    n=len(x)
    def loss(a:A)->tuple[float,A]:
        w=a.reshape(5,-1)
        vals=x@w.T
        vals-=vals.max(axis=1,keepdims=True)
        p=np.exp(vals)
        total=p.sum(axis=1)
        obj=float((np.log(total)-vals[np.arange(n),y]).sum())+0.001*float(a@a)
        p/=total[:,None]
        p[np.arange(n),y]-=1
        return obj,(p.T@x).ravel()+.002*a
    return minimize(loss,np.zeros(5*x.shape[1]),method="L-BFGS-B",jac=True,options={"maxiter":120}).x.reshape(5,-1)

def measure(x:A,labels:I)->tuple[float,int,int]:
    high=-1.
    left=right=0
    for j in range(5):
        ix=np.flatnonzero(labels==j)
        a=x[ix,:4]
        norm=(a*a).sum(axis=1)
        for k in range(0,len(ix),128):
            d=norm[k:k+128,None]+norm-2*(a[k:k+128]@a.T)
            ind=int(d.argmax())
            u,v=divmod(ind,len(ix))
            if d[u,v]>high:high=float(d[u,v]);left=int(ix[k+u]);right=int(ix[v])
    return (high/3)**.5,left,right

def run(name:str,root:Path,stem:str,n:int)->None:
    x,y=read(root,stem)
    w=learn(x,y)
    z=(x@w.T).argmax(axis=1)
    np.savetxt("work/"+name+".init",w,fmt="%.15g")
    core=measure(x[:n],z[:n])
    whole=measure(x,z)
    print(name,int((z==y).sum()),*core,*whole,flush=True)

if __name__=="__main__":
    if len(sys.argv)==1:
        for key,sites in cases().items():
            for seed in (191,747):
                tag=f"{key}-{seed}"
                run(tag,Path("."),tag,len(sites))
    else:
        for key in sys.argv[1:]:run(key,Path("../borsukcomplete4"),key,46)
