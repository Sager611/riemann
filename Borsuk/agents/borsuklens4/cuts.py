"""Sample exact integer point subsets of six relaxed cuts. Not a continuum bound."""
from __future__ import annotations
from dataclasses import dataclass
from math import sqrt
from pathlib import Path
import sys
import time
import numpy as np
from numpy.typing import NDArray
from graph import distances,colorable

S=10**7
Q=3*(9998*S//10000)**2
V=tuple[float,float,float,float]
Float=NDArray[np.float64]
Int=NDArray[np.int64]
a=sqrt(.75)
R=.99999
D=2*a
O=(0.,0.,0.,0.)

@dataclass(frozen=True)
class Cut:
    name:str
    center:V
    blockers:tuple[V,...]
    r:float=R

    def balls(self)->list[tuple[V,float]]:
        return [(self.center,self.r),((a,0.,0.,0.),D),((-a,0.,0.,0.),D),*((b,D) for b in self.blockers)]

def two(s:float,v:float)->tuple[V,...]:
    return ((s,v,0.,0.),(s,-v,0.,0.))

def tri(s:float,v:float)->tuple[V,...]:
    return ((s,v,0.,0.),(s,-v/2,v*a,0.),(s,-v/2,-v*a,0.))

def tetra()->tuple[V,...]:
    return tuple((.85,i*.12,j*.12,i*j*.12) for i in (-1,1) for j in (-1,1))

cuts=[Cut("contacts",O,tri(0.,R)),Cut("large4",O,tetra()),
      Cut("large3",O,tri(.85,.2)),Cut("slide",(0.,0.,0.,.49),two(.866,.008)),
      Cut("medium",O,two(.85,.2)),Cut("weak",O,two(.866,.008))]

def sample(case:Cut,n:int,seed:int)->Int:
    rng=np.random.default_rng(seed)
    directions=rng.standard_normal((n,4))
    # Add an equator, retain both signs of each sampled direction.
    directions[::11,0]=0
    directions[1::2]=-directions[::2]
    directions/=np.linalg.norm(directions,axis=1)[:,None]
    origin=np.asarray(case.center)
    radial=np.full(n,2.)
    for center,radius in case.balls():
        p=np.asarray(center)-origin
        dot=directions@p
        radial=np.minimum(radial,dot+np.sqrt(dot**2+(radius-4/S)**2-p@p))
    return np.rint(S*(origin+directions*radial[:,None])).astype(np.int64)

def inside(case:Cut,pts:Int)->None:
    if np.max(np.abs(pts))>2*S:raise ArithmeticError("scale")
    # Outward centre rounding and inward radius shrink; squared norm is integral.
    for center,radius in case.balls():
        p=np.rint(np.asarray(center)*S).astype(np.int64)
        d=((pts-p)**2).sum(axis=1)
        if int(d.max())>(int(radius*S)-1)**2:raise ArithmeticError(case.name)

def solve(case:Cut,n:int,seed:int,conflicts:int)->str:
    begin=time.process_time()
    p=sample(case,n,seed)
    inside(case,p)
    d=distances(p)
    labels:list[int]=[]
    d-=Q
    state,k,edges,budget=colorable(d,0,conflicts,labels)
    del d
    worst=-1
    stem=f"{case.name}-{n}-{seed}"
    if state=="S":
        if len(labels)!=n:raise ArithmeticError("labels")
        worst=max(int(distances(p[np.asarray(labels)==j]).max()) for j in set(labels))
        if worst>Q:raise ArithmeticError("invalid witness")
        Path(f"work/{stem}.col").write_text("".join(map(str,labels))+"\n")
    print(stem,state,k,edges,budget,worst,sqrt(max(worst,0)/3)/S,round(time.process_time()-begin,3),flush=True)
    return state

if __name__=="__main__":
    n,seed,budget=map(int,sys.argv[1:4])
    for case in cuts:
        if len(sys.argv)>4 and case.name not in sys.argv[4:]:continue
        if solve(case,n,seed,budget)=="U":break
