"""Minimax trials on the training panel; diagnostics are not confidence bounds."""
from __future__ import annotations

import sys
from collections.abc import Iterator
from dataclasses import dataclass

import numpy as np

from core import WORK, A, clip, ratio, weights


@dataclass(frozen=True)
class Tilt:
    axis: str
    lam: float
    floor: float
    loss: float
    intercept: float
    c: float

    @property
    def key(self) -> str:
        return f'{self.axis}:{self.lam:g}:{self.floor:g}:{self.loss:g}:{self.intercept:g}:{self.c:g}'

    def __call__(self,t: A) -> A:
        z=self.lam*t[...,6]+self.intercept
        z+=self.floor*(t[...,8]-.45)
        if self.axis=='sq':
            z-=self.loss*(t[...,22]-.0125)
        elif self.axis=='soft':
            z-=self.loss*(t[...,17]-.055)
        elif self.axis=='max':
            z-=self.loss*(t[...,15]-.27)
        elif self.axis=='radial':
            z-=self.loss*(t[...,13]-1.2)
        return clip(z,self.c)


def candidates() -> Iterator[Tilt]:
    for c in (5,10,20):
        for lam in (0,10,20,30):
            for floor in (0,20,40,80):
                for inter in (-1,0,1):
                    yield Tilt('h',lam,floor,0,inter,c)
                    for key,rates in (('sq',(80,180)),('soft',(20,40,80)),
                                      ('max',(30,60,120)),('radial',(10,20))):
                        for v in rates:
                            yield Tilt(key,lam,floor,v,inter,c)


def tune(t: A) -> list[tuple[float,str,int,float]]:
    b=t[:,:,1]
    result=[]
    for tilt in candidates():
        w=tilt(t)
        val=(b*w).sum(1)/w.sum(1)
        idx=int(val.argmax())
        eff=w.sum(1)**2/(w*w).sum(1)
        result.append((float(val[idx]),tilt.key,idx,float(eff.min())))
    return sorted(result)


def main(count: int) -> None:
    fs=[]
    rows=[]
    for i in range(count):
        z=WORK/f'dev{i}.npy'
        if z.exists():
            t=np.load(z)
            fs.append(i)
            rows.append(t[:,[1,6,8,13,15,17,22]])
    p=np.stack(rows)
    del rows
    a=np.zeros((len(fs),p.shape[1],24),dtype=np.float32)
    a[:,:,[1,6,8,13,15,17,22]]=p
    del p
    analysis=tune(a)
    for key in ('h','sq','soft','max','radial'):
        for c in (10,20):
            val,name,index,eff=next(x for x in analysis if x[1].startswith(key+':')
                                    and x[1].endswith(':'+str(c)))
            print(name,round(val,4),fs[index],round(eff,1),flush=True)
    for tilt in (Tilt('h',20,0,0,0,10),Tilt('h',0,40,0,0,10),Tilt('soft',20,0,40,0,10)):
        y=tilt(a)
        val=(y*a[:,:,1]).sum(1)/y.sum(1)
        i=int(val.argmax())
        print(tilt.key,fs[i],round(float(val[i]),4))
    with (WORK/'ranking.tsv').open('w') as f:
        for k in fs:
            t=np.load(WORK/f'dev{k}.npy')
            vals=[ratio(t[:,1],w)[0] for _,w in weights(t)]
            print(k,*vals,sep='\t',file=f)


if __name__=='__main__':
    main(int(sys.argv[1]))
