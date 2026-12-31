"""Centred fan sampling, weights and ratio diagnostics."""
import sys
from collections.abc import Iterator
from ctypes import CDLL, c_double, c_int
from dataclasses import dataclass
from math import sqrt
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
WORK=HERE/'work'
BASE=HERE.parent
sys.path.insert(0,str(BASE/'borsukrot4'))
from attack import A, panel


@dataclass(frozen=True)
class Case:
    key: str
    x: A
    contacts: int=0
    invalid: bool=False
    exact: bool=False


def frames(count: int,seed: int) -> A:
    # Rows are the five unit simplex directions. O(4) and SO(4) agree by permutation.
    return np.ascontiguousarray(panel(count,seed=seed).transpose(0,2,1)/sqrt(.8))


def compute(c: Case,g: A) -> A:
    import numpy.ctypeslib as ctl
    lib=CDLL(str(WORK/'fan.so'))
    arr=ctl.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn=lib.sample
    fn.argtypes=(c_int,arr,c_int,arr,arr,c_double,c_double,c_int,c_int)
    fn.restype=c_int
    x=np.ascontiguousarray(c.x,dtype=np.float64)
    assert x.shape==(len(x),4) and g.shape==(len(g),5,4)
    t=np.zeros((len(g),28))
    result=fn(len(x),x,len(g),g,t,1-7e-6,5e-6,c.contacts,int(c.invalid))
    if result<0:
        raise ValueError(f'{c.key}: {result}')
    assert np.isfinite(t).all() and (t[:,:4]==np.sort(t[:,:4],axis=1)).all()
    return t


def clip(a: A,k: float=10.) -> A:
    return np.exp(np.clip(a,-np.log(k),np.log(k)))


def weights(t: A) -> Iterator[tuple[str,A]]:
    yield 'plain',np.ones(len(t))
    yield 'raw20',clip(20*t[:,4])
    yield 'odd20',clip(20*t[:,5])
    yield 'reverse',clip(-20*t[:,6])
    for lam in (5,10,20,30,40):
        for k in (3,10,30):
            yield f'h{lam}x{k}',clip(lam*t[:,6],k)
    yield 'smin',clip(40*(t[:,8]-.45))
    # Contact mass, angular proximity, minimum and mean alignment.
    for j,key,f in [(9,'contacts',12),(10,'tipmin',14),(11,'tipmean',30),
                    (12,'apex15',45),(13,'apex25',25),(14,'apex35',18),
                    (15,'worst',65),(16,'cover',1.5),(17,'excess',50),
                    (18,'budget',35),(19,'bisect',15),(20,'outer',16),(21,'seam',22),
                    (22,'spread',90),(23,'loss',20)]:
        yield key,clip((1 if j<12 or j==22 else -1)*f*(t[:,j]-t[:,j].mean()))
    for a,b in [(0,40),(0,80),(0,160),(10,40),(20,40),(30,40),(20,80)]:
        yield f'joint{a}_{b}',clip(a*t[:,6]-b*(t[:,17]-.055))
    # Bounded odds tilted by distance of the worst occupied cell from the axis.
    yield 'cap',np.where(t[:,16]==0,10.,.1)
    yield 'tail1',np.where(t[:,16]<=1,10.,.1)
    yield 'affine',np.maximum(.05,1+5*t[:,6])


def ratio(t: A,w: A) -> tuple[float,float,float]:
    x=t/w.mean()*w
    val=float(x.mean())
    sigma=float(np.linalg.norm((t-val)*w)/w.sum())
    eff=float(w.sum()**2/(w@w))
    return val,sigma,eff


def summary(t: A) -> list[float]:
    vals=[ratio(t[:,1],w)[0] for _,w in weights(t)]
    return [*t[:,:4].mean(0),t[:,7].mean(),(t[:,1]==0).mean(),(t[:,16]==0).mean(),
            np.mean(t[:,16]),*vals]


def headers() -> list[str]:
    return ['strict','9999','999','995','supportgap','good','safe','covercount',
            *(k for k,_ in weights(np.zeros((1,24))))]


def report(key: str,t: A) -> None:
    print(key,' '.join(f'{k}={v:.4f}' for k,v in zip(headers(),summary(t),strict=True)
             if k in ('9999','strict','safe','good','supportgap','raw20','h20x10','joint20_40','cap','tail1','covercount')),flush=True)
