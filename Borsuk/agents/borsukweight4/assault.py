"""Second adaptive adversary: short edge variations and many contacts."""
import sys
import time

import numpy as np

from adverse import Spec, forge, points, proposals
from cases import paired, unit
from challenge import header, save
from core import WORK, Case, compute, frames
from excite import add


def assault(index: int,seed: int=719005) -> Case:
    rng=np.random.default_rng(seed+index)
    shape=('short','short','short','short','slab','simplex4','gram','gram')[index%8]
    r=float(rng.choice((.335,.338,.340,.342,.344,.346,.348,.35,.352,.354)))+rng.uniform(-.0008,.0008)
    base=seed+index
    sc=Spec(index,base,r,shape,('fill','stars','greedy','circle','ease','hard','cap','cluster')[(index//8)%8],
            float(rng.choice((0.,.04,.12,.25,.5))),1536)
    if index<256:
        y=forge(sc)
    elif index<384:
        u=unit(np.array([0.,0.,0.,1.])+rng.normal(size=4)*rng.uniform(0.,2.))
        y=add(Spec(index,base,r,shape,sc.mode,min(.04,sc.tilt),1536),u,frames(256,744111),
              ('B','G','J','D')[index%4])
    else:
        p=points(sc,rng)
        cand=proposals(p,r,80000,rng)
        # Intersections of several short-contact completion layers with opposite angular offsets.
        z=unit(np.ones((6,1))*np.array([0.,0.,0.,1.])+rng.normal(size=(6,4))*rng.uniform(.1,2.))
        rank=cand@z.T
        v=rank.max(1)-rng.uniform(0,.15)*np.abs(cand[:,3])
        if index%3==0:
            v*=-1
        if index%3==1:
            v=np.abs(cand@z[0])
        x=np.empty((774,4))
        x[:len(p)]=p
        k=len(p)
        for i in np.argsort(-v):
            if k>=768:
                break
            if (x[:k]@cand[i]).min()>=r-.5-2e-12:
                x[k]=cand[i]
                k+=1
        y=Case(sc.shape,x[:k].copy(),len(p))
    return paired(Case(f'assault{index}-{shape}',y.x,y.contacts),768,base+523)


def run(left: int,right: int) -> None:
    g=frames(1024,840917)
    start=time.monotonic()
    with (WORK/f'assault{left}.tsv').open('w') as f:
        print(header(),file=f)
        for i in range(left,right):
            y=assault(i)
            t=compute(y,g)
            r=float((y.x*y.x).sum(1).max())
            print(save(t,y.key,'assault','wide',r,len(y.x)),file=f,flush=True)
            np.save(WORK/f'attack{i}.npy',t.astype(np.float32))
            if i%20==0:
                print(i,time.monotonic()-start,flush=True)


if __name__=='__main__':
    run(int(sys.argv[1]),int(sys.argv[2]))
