"""Choose a fixed nested family of normal spaces from the 38 successful score files."""
from itertools import permutations
from pathlib import Path
from math import cos,sin,pi
import numpy as np
from numpy.typing import NDArray

A=NDArray[np.float64]
names=[row.split()[0] for row in Path("allverified.tsv").read_text().splitlines()]

def triangle(theta:int,flip:int)->A:
    t=2*pi*theta/3
    return np.array([[cos(t),sin(t)],[-flip*sin(t),flip*cos(t)]])

def original(name:str)->A:
    w=np.loadtxt(f"scores/{name}.txt")
    w-=w.mean(axis=0)
    return w/np.linalg.norm(w[:,:4])

# For every relabelling and contact-plane symmetry the best transverse orthogonal
# transformation is the 2-by-2 polar factor. Record both changes for replay.
indices=np.array(list(permutations(range(5))))
planar=np.stack([triangle(i,j) for i in range(3) for j in (1,-1)])
def align(w:A,base:A)->tuple[A,int,int,A]:
    a=w[indices]
    p=a[:,:,:2]@planar[:,None]
    product=a[:,:,2:4].transpose(0,2,1)@base[:,2:4]
    l,d,r=np.linalg.svd(product)
    o=l@r
    merit=(p*base[:,:2]).sum(axis=(2,3))+d.sum(axis=1)
    g,k=np.unravel_index(merit.argmax(),merit.shape)
    out=a[k].copy()
    out[:,:2]=p[g,k]
    out[:,2:4]=out[:,2:4]@o[k]
    return out,int(g),int(k),o[k]

def main()->None:
    full=[original(n) for n in names]
    base=full[0][:,:4]
    for _ in range(10):
        regs=[align(w,base) for w in full]
        av=np.mean([w[:,:4] for w,_,_,_ in regs],axis=0)
        base=av/np.linalg.norm(av)
    stacked=np.stack([w[:,:4].ravel() for w,_,_,_ in regs])
    _,values,basis=np.linalg.svd(stacked-av.ravel(),full_matrices=False)
    print("relative scales",values[:8]/len(names)**.5)
    np.savetxt("family.tsv",np.vstack((av.ravel(),basis[:3])),fmt="%.9f")
    with Path("starts.tsv").open("w") as f:
        for name,(w,g,_,rot) in zip(names,regs,strict=True):
            c=basis[:3]@(w[:,:4]-av).ravel()
            angle=np.arctan2(rot[1,0],rot[0,0])
            flip=1 if np.linalg.det(rot)>0 else -1
            print(name,g,flip,angle,*c,*w[:,4],file=f)

if __name__=="__main__":main()
