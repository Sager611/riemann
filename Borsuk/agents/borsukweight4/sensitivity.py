"""Directional and cut-depth sensitivity on a prespecified corner of the fresh panel."""
import csv
from math import log

import numpy as np

from analytic import search
from challenge import ends, shortlist
from core import HERE, WORK, A, Case, frames
from outer import outer
from stats import weighted


def outer_test(g: A) -> None:
    for key in ('32204-short-fill','assault347-short.p768.719875','42003-gram-fill'):
        with np.load(WORK/'final'/f'{key}.npz') as raw:
            t=raw['t'][:len(g)]
            u=raw['u'][:len(g)]
        with np.load(WORK/'final'/f'{key}.cloud.npz') as cloud:
            c=Case(key,cloud['x'])
        lo,hi=ends(shortlist['C'],t)
        fine=outer(c,g,121)
        rough=outer(c,g,52)
        assert np.all(fine[:,0]<=u[:,0]) and np.all(u[:,0]<=rough[:,0])
        assert np.all(t[:,0]<=fine[:,0])
        print(key,*(round(weighted(y[:,0],lo,hi)[0],5) for y in (rough,u,fine)),flush=True)


def controls(g: A) -> None:
    for k in (1,2):
        t=np.load(WORK/f'm{k}-0.366000-60781.npy')[:len(g)]
        q=search(k,.366,g,16,600000)
        assert np.allclose(t[:,:5],q[:,:5])
        assert np.all(q[:,5]<=t[:,6]) and np.all(t[:,5]<=q[:,6])
        h=t[:,:5]
        w=np.clip(np.exp(20*(h.sum(1)-2.5)+40*h.min(1)-19),.05,20)
        print(k,*(round(float(np.average(b,weights=w)),5)
              for b in (t[:,5],q[:,5],q[:,6],t[:,6])),flush=True)


def group() -> None:
    names=('cov1','cov2','cov3','cov4','half')
    fields=['key','size','r','N','plain','U','ambiguous','C','C_se','C_mid','C_upper','C_upperse']
    with (HERE/'PILOT.tsv').open('w') as f:
        print(*fields,sep='\t',file=f)
        size=0
        for folder in names:
            with (WORK/folder/'stats.tsv').open() as fp:
                for row in csv.DictReader(fp,delimiter='\t'):
                    print(*(row[k] for k in fields),sep='\t',file=f)
                    size+=1
    print('pilot',size,flush=True)
    with (HERE/'CONFIRM.tsv').open() as fp:
        rows=[r for r in csv.DictReader(fp,delimiter='\t') if r['weight']=='C']
    assert len(rows)==15 and min(float(r['bet85']) for r in rows)>log(len(rows)/.05)


if __name__=='__main__':
    group()
    q=frames(4096,60781)
    outer_test(q[:512])
    controls(q[:512])
