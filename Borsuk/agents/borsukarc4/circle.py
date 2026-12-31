"""Search for true five-pair blockers, not just first-order stationary examples."""
from itertools import product
from pathlib import Path
import numpy as np
from affine import A
from core import cases,core

def pair_map(points:A,w:A,target:float)->tuple[A,A,A]:
    norms=(points*points).sum(axis=1)
    d2=norms[:,None]+norms-2*(points@points.T)
    i,j=np.nonzero(np.triu(d2>3*target*target,1))
    score=points@w.T
    gap=score[:,None,:]-score[:,:,None]
    values=np.maximum(gap[i],gap[j])
    diag=np.arange(5)
    values[:,diag,diag]=-100
    return i,j,values

def solve(points:A,w:A,target:float)->tuple[float,float,A,A,A]:
    i,j,values=pair_map(points,w,target)
    z=np.zeros(5)
    for it in range(250):
        worst=(values+z).max(axis=2)
        update=worst.min(axis=0)
        err=update-z
        if err.max()-err.min()<1.e-10:break
        z=.5*(z+update)
        z-=z[4]
    idx=worst.argmin(axis=0)
    return float(err.min()),float(err.max()),z,i[idx],j[idx]

def run()->None:
    w=np.loadtxt("family.tsv")[0].reshape(5,4)
    for name in ("pentagon","decagon","pentagonDense","decagonDense"):
        pts=np.array(core(name))
        lo,hi,b,i,j=solve(pts,w,.9485)
        print(name,lo,hi,flush=True)
    spec=cases()["decagonDense"]
    take=[k for k,(a,t) in enumerate(spec) if a.startswith("P") or t%5==0]
    pts=pts[take]
    labels=[spec[k] for k in take]
    for g in (1,-1):
        normals=w.copy()
        normals[:,1]*=g
        lo,hi,b,i,j=solve(pts,normals,.9485)
        print("ring",g,lo,hi,b,[(labels[u],labels[v]) for u,v in zip(i,j,strict=True)],flush=True)
    # Symmetric challengers: rings at three contacts, three opposite sites, axial poles.
    p=np.array(core("pentagon")[:3])
    def rings(a:float,r:float,h:float,sign:int)->A:
        out=[tuple(x) for x in p]
        for x,t in product(p,np.arange(0,360,5)):
            u=np.deg2rad(t)
            out.append((sign*x[0]*a,sign*x[1]*a,r*np.cos(u),r*np.sin(u)))
            if np.array_equal(x,p[0]):out.append((0.,0.,h*np.cos(u),h*np.sin(u)))
        return np.array(out)
    for sign in (-1,1):
        for a in np.linspace(.05,.95,19):
            r=min(np.sqrt(3*(1-a*a))*.5,np.sqrt(max(0.,3-(1+a)**2)) if sign<0 else np.sqrt(2-a-a*a))
            if r==0:continue
            pts=rings(float(a),float(r),np.sqrt(.75),sign)
            lo,hi,b,i,j=solve(pts,w,.9485)
            print("symmetric",sign,a,r,lo,hi,flush=True)

if __name__=="__main__":run()
