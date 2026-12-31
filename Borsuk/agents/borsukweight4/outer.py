"""Cell diameter bounds on the contact/landmark outer body; numerical only."""
import sys
import time
from ctypes import CDLL, c_double, c_int

import numpy as np

from adverse import forge, schedule
from cases import paired, previous
from challenge import bound, ends, shortlist
from core import WORK, A, Case, compute, frames, ratio


def outer(c: Case,g: A,d: int=85) -> A:
    import numpy.ctypeslib as ctl
    arr=ctl.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn=CDLL(str(WORK/'fan.so')).boundcells
    fn.argtypes=(c_int,arr,c_int,arr,arr,c_double,c_int)
    fn.restype=c_int
    assert not c.invalid and c.x.shape==(len(c.x),4) and g.shape==(len(g),5,4)
    R=np.linalg.norm(c.x,axis=1).max()+1e-8
    out=np.empty((len(g),4))
    fn(len(c.x),np.ascontiguousarray(c.x),len(g),g,out,float(R),d)
    return out


def pilot(N: int,d: int) -> None:
    g=frames(N,8604)
    cases=[list(previous())[-3],forge(schedule(322)),forge(schedule(123))]
    for c in cases:
        for x in (c,paired(c,2048,410)):
            t=compute(x,g)
            t0=time.monotonic()
            u=outer(x,g,d)
            assert np.all(u[:,0]>=t[:,0])
            print(x.key,'time',round(time.monotonic()-t0,2),'counts',
                  round(t[:,1].mean(),4),*np.round(u.mean(0),4),'J/G/B',flush=True)
            for k in ('J','G','B'):
                h=shortlist[k]
                print(k,round(ratio(u[:,0],h(t))[0],4),round(bound(u[:,0],*ends(h,t)),4),
                      round(ratio(t[:,1],h(t))[0],4),flush=True)


if __name__=='__main__':
    pilot(int(sys.argv[1]),int(sys.argv[2]))
