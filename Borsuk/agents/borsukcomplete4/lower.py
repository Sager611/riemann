"""An exact lower witness on a subset of each snapped completion sample."""
from __future__ import annotations
from pathlib import Path
import gzip
from math import isqrt
import sys
import numpy as np
from numpy.typing import NDArray
from core import core

I=NDArray[np.int64]
S=10**8

def clique(p:I,seed:int)->tuple[int,list[int]]:
    # Farthest-first 6-clique on non-core grid points.
    best=0
    choice:list[int]=[]
    rng=np.random.default_rng(seed)
    norm=(p*p).sum(axis=1)
    for start in rng.integers(0,len(p),size=200):
        sel=[int(start)]
        score=np.full(len(p),5*S*S,dtype=np.int64)
        for _ in range(5):
            i=sel[-1]
            score=np.minimum(score,norm+norm[i]-2*(p@p[i]))
            sel.append(int(score.argmax()))
        # Exchange one vertex while the bottleneck improves.
        for j in range(12):
            i=j%6
            idx=sel[:i]+sel[i+1:]
            candidates=(norm[:,None]+norm[idx]-2*(p@p[idx].T)).min(axis=1)
            sel[i]=int(candidates.argmax())
        d=min(int(((p[u]-p[v])**2).sum()) for u in sel for v in sel if u!=v)
        if d>best:best,choice=d,sel
    return best,choice

def main()->None:
    for name in sys.argv[1:]:
        data=Path(f"data/{name}.gz")
        p=np.fromstring(gzip.decompress(data.read_bytes()),sep=" ",dtype=np.int64).reshape(-1,4)
        k=len(core(name.split("-")[0]))
        v,ind=clique(p[k:1536],72)
        print(name,isqrt(v//3),*(j+k for j in ind),flush=True)

if __name__=="__main__":
    main()
