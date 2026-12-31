"""What mesh resolution might the uniform signed bound require? Numerical stress, fixed bodies."""
import sys
import time

import numpy as np

from cases import unit
from challenge import ends, shortlist
from core import HERE, WORK, A, Case, compute, frames
from outer import outer
from stats import bet, weighted


def traversal(u: A) -> list[int]:
    score=np.ones(len(u))
    order=[]
    for _ in range(len(u)):
        i=int(score.argmax())
        order.append(i)
        score=np.minimum(score,1-np.abs(u@u[i]))
        score[i]=-1.
    assert sorted(order)==list(range(len(u)))
    return order


def main(N: int) -> None:
    g=frames(N,194623)
    names=(HERE/'confirm.txt').read_text().splitlines()
    ref=unit(np.random.default_rng(518500).normal(size=(2048,4)))
    common=np.ones(2048,dtype=bool)
    for name in names:
        with np.load(WORK/'final'/f'{name}.cloud.npz') as data:
            x=data['x']
            u=x[-4096::2]-x[-4095::2]
            common&=np.linalg.norm(u-ref,axis=1)<1e-10
    indices=np.flatnonzero(common)
    print('matched',len(indices),flush=True)
    order=indices[traversal(ref[indices])]
    start=time.monotonic()
    with (HERE/'NET.tsv').open('w') as f:
        print('key','N','directions','r','meanU','meanSupportGap','nominal','upper','se','ESS','bet85',sep='\t',file=f)
        for name in names:
            with np.load(WORK/'final'/f'{name}.cloud.npz') as data:
                x=data['x']
                k=int(data['contacts'])
            contacts=x[:k]
            assert k in (3,4,5)
            a=np.linalg.lstsq(np.vstack((contacts.T,np.ones(k))),np.array([0.,0.,0.,0.,1.]),rcond=None)[0]
            R=np.linalg.norm(contacts,axis=1)
            assert np.ptp(R)<1e-8 and min(a)>0 and np.linalg.norm(a@contacts)<1e-7
            y=x[-4096:].reshape(-1,2,4)[order]
            vals=[]
            for n in (32,64,128,256,512,1024,len(order)):
                c=Case(name,np.vstack((contacts,y[:n].reshape(-1,4))),k)
                t=compute(c,g)
                b=outer(c,g,96)[:,0]
                tilt=shortlist['C']
                w=tilt(t)
                lo,hi=ends(tilt,t)
                upper,se,ess=weighted(b,lo,hi)
                vals.append(upper)
                print(name,N,n,*(f'{float(v):.7f}' for v in (R[0]**2,b.mean(),t[:,7].mean(),
                      np.average(b,weights=w),upper,se,ess,bet(b,lo,hi,.85,20))),sep='\t',file=f,flush=True)
            print(name,round(time.monotonic()-start,1),*np.round(vals,3),flush=True)


if __name__=='__main__':
    main(int(sys.argv[1]))
