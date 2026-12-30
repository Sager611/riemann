"""Measure how much of a learned colouring is predicted by the nearest compatible support sites."""
from pathlib import Path
import numpy as np
from numpy.typing import NDArray
import gzip

A=NDArray[np.float64]
I=NDArray[np.int64]
def dist(a:A,b:A)->A:
    return (a*a).sum(axis=1)[:,None]+(b*b).sum(axis=1)-2*(a@b.T)

def fit(x:A,y:I,m:int)->float:
    # freeze the first m labels. Assign each unseen site to minimise maximum
    # distance to that colour's sites, then evaluate the whole induced partition.
    a=x[:m]
    labels=y.copy()
    for lo in range(m,len(x),96):
        d=dist(x[lo:lo+96],a)
        costs=np.array([d[:,y[:m]==j].max(axis=1) for j in range(5)])
        labels[lo:lo+96]=costs.argmin(axis=0)
    worst=0.
    for j in range(5):
        group=x[labels==j]
        for lo in range(0,len(group),160):
            worst=max(worst,float(dist(group[lo:lo+160],group).max()))
    return (worst/3)**.5

def test(name:str)->None:
    p=Path("data")
    x=np.fromstring(gzip.decompress((p/(name+".gz")).read_bytes()),sep=" ").reshape(-1,4)[:16384]/1.e8
    for m in (1536,4096,8192):
        initial=(p/f"{name}-{m}.col").read_text().strip()
        y=np.array([int(l) for l in initial]+[-1]*(len(x)-m),dtype=np.int64)
        score=fit(x,y,m)
        print(name,m,round(score,7),flush=True)

if __name__=="__main__":
    for line in Path("lower.tsv").read_text().splitlines():
        test(line.split()[0])
