"""Direct width-one controls: revolution and both Meissner lifts. No cloud support proxy."""
import sys
import time
from ctypes import CDLL, c_double, c_int
from math import sqrt

import numpy as np

from cases import rev
from challenge import shortlist
from core import WORK, A, frames, ratio


def search(kind: int,r: float,g: A,depth: int=12,budget: int=120000) -> A:
    import numpy.ctypeslib as ctl
    ptr=ctl.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn=CDLL(str(WORK/'fan.so')).analytic
    fn.argtypes=(c_int,c_double,c_int,ptr,ptr,c_int,c_int)
    fn.restype=c_double
    out=np.empty((len(g),8))
    mix=(sqrt(r)-.5)/(sqrt(.375 if kind else 1/3)-.5)
    assert 0<=mix<=1+1e-12
    e=fn(kind,mix,len(g),g,out,depth,budget)
    assert e<5e-11 and np.abs(out[:,:5]-.5).max()<sqrt(r)-.5+1e-7,e
    return out


def evaluate(key: str,t: A) -> None:
    h=t[:,:5]
    d=np.zeros((len(h),28))
    d[:,6]=h.sum(1)-2.5
    d[:,8]=h.min(1)
    vals=[]
    for name in ('plain','S20','B','G','J'):
        w=shortlist[name](d)
        a=ratio(t[:,5],w)
        b=ratio(t[:,6],w)
        vals.extend((a[0],b[0],b[1],b[2]))
    print(key,len(d),int(t[:,7].mean()),*(round(x,5) for x in vals),flush=True)


def pilot(N: int,seed: int,depth: int) -> None:
    g=frames(N,seed)
    t0=time.monotonic()
    for k,r in [(0,1/3),(1,.366),(2,.366)]:
        t=search(k,r,g,depth)
        evaluate(str(k),t)
        if k==0:
            s,v=rev(N,seed)
            assert np.all(t[:,5]<=v) and np.all(t[:,6]>=v)
            assert np.abs(np.sort(s,axis=1)-np.sort(t[:,:5],axis=1)).max()<1e-10
        q=search(k,r,np.ascontiguousarray(-g),depth)
        assert np.abs(t[:,:5]+q[:,:5]-1).max()<1e-7
        print('time',time.monotonic()-t0,flush=True)


def sweep(N: int,seed: int,depth: int) -> None:
    g=frames(N,seed)
    for k in range(3):
        for r in ((.314,.32,1/3) if k==0 else (.314,1/3,.35,.36,.366)):
            t=search(k,r,g,depth)
            evaluate(f'm{k}-{r:.6f}',t)
            np.save(WORK/f'm{k}-{r:.6f}-{seed}.npy',t)


def held(N: int,seed: int,depth: int) -> None:
    g=frames(N,seed)
    for k in range(3):
        r=.366 if k else 1/3
        t=search(k,r,g,depth)
        evaluate(f'm{k}-{r:.6f}',t)
        np.save(WORK/f'm{k}-{r:.6f}-{seed}.npy',t)
        if k==0:
            s,v=rev(N,seed)
            assert np.all(t[:,5]<=v) and np.all(t[:,6]>=v)
            assert np.abs(np.sort(s,axis=1)-np.sort(t[:,:5],axis=1)).max()<1e-10
            t[:,5]=v
            t[:,6]=v
            evaluate('rev-exact',t)


if __name__=='__main__':
    {'pilot':pilot,'sweep':sweep,'held':held}[sys.argv[1]](int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]))
