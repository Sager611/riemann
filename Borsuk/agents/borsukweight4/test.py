"""Evaluate the one-cell envelope and the support interval with matched landmarks."""
from __future__ import annotations

import sys
import time
from collections.abc import Iterator
from pathlib import Path

import numpy as np

from cases import paired
from challenge import adversaries, bound, ends, fixture_samples, shortlist
from core import WORK, A, Case, compute, frames, ratio
from excite import attack
from outer import outer

CHECK=('plain','S20','B','G','J','H','A','C','I')


def collection(group: str) -> Iterator[Case]:
    if group=='data':
        yield from fixture_samples()
    elif group=='adv':
        yield from adversaries()
    elif group=='half':
        import json
        from math import cos, pi, sin, sqrt

        from core import BASE
        p=[[cos(i*2*pi/3),sin(i*2*pi/3),0.,0.] for i in range(3)]
        data=json.loads((BASE/'borsukhalf4/testsets.json').read_text())
        for name,x in data.items():
            yield Case('half-'+name,np.array(p+x)/sqrt(3),3)
    elif group=='exc':
        g=frames(256,21095)
        for i in range(128):
            yield attack(i,g)
    else:
        raise ValueError(group)


def candidates(group: str,left: int,right: int) -> Iterator[Case]:
    for i,c in enumerate(collection(group)):
        if i>=right:
            break
        if i<left or c.invalid:
            continue
        r=float((c.x*c.x).sum(1).max())
        if .31398<=r<=.36601 or c.key.startswith('tilt'):
            yield c


def scores(t: A,u: A,key: str,r: float,n: int) -> str:
    fields=[key,str(n),f'{r:.9f}',str(len(t))]
    score=[t[:,1].mean(),t[:,7].mean(),u[:,0].mean(),u[:,1].mean(),u[:,2].mean()]
    for name in CHECK:
        h=shortlist[name]
        w=h(t)
        x,s,e=ratio(t[:,1],w)
        y,c,_=ratio(u[:,0],w)
        a,b=ends(h,t)
        z=bound(u[:,0],a,b)
        zz,f,_=ratio(u[:,0],np.where(u[:,0]>z,b,a))
        assert abs(z-zz)<1e-8
        score.extend((x,s,e/len(t),ratio(t[:,2],w)[0],y,c,z,f))
    for k in ('D','E','F'):
        score.append(ratio(t[:,1],shortlist[k](t))[0])
    return '\t'.join([*fields,*(f'{float(v):.7f}' for v in score)])


def headers() -> str:
    fields=['key','size','r','N','rawB','gap','U','ambiguous','planes']
    fields.extend(f'{name}{suf}' for name in CHECK
                  for suf in ('','_se','_ess','_999','_mid','_midse','_upper','_upperse'))
    return '\t'.join([*fields,'D','E','F'])


def test(folder: str,cases: Iterator[Case],pairs: int,N: int,seed: int,depth: int) -> None:
    g=frames(N,seed)
    t0=time.monotonic()
    out=WORK/folder
    out.mkdir(exist_ok=True)
    with (out/'stats.tsv').open('w') as f:
        print(headers(),file=f)
        for i,c in enumerate(cases):
            key=c.key.replace(' ','_')
            filename=out/f'{key}.npz'
            r=float((c.x*c.x).sum(1).max())
            if i%10==0 or N>=1024:
                print(folder,i,key,round(time.monotonic()-t0,1),flush=True)
            if filename.exists():
                with np.load(filename) as saved:
                    t,u=saved['t'],saved['u']
                    assert len(t)==N and saved['seed']==seed and saved['depth']==depth and saved['pairs']==pairs
            else:
                q=paired(c,pairs,518500) if pairs else c
                t=compute(q,g)
                u=outer(q,g,depth)
                if N>=1024:
                    np.savez_compressed(out/f'{key}.cloud',x=q.x,contacts=q.contacts)
                np.savez_compressed(filename,t=t,u=u,seed=seed,depth=depth,pairs=pairs)
            assert np.all(t[:,0]<=u[:,0]),key
            print(scores(t,u,key,r,len(c.x)+2*pairs),file=f,flush=True)
    print(folder,'elapsed',round(time.monotonic()-t0,1),flush=True)


def named(keys: set[str]) -> Iterator[Case]:
    from cases import controls, previous
    from challenge import training
    remaining=keys.copy()
    for sel in sorted(keys):
        if sel.startswith('assault'):
            from assault import assault
            sample=assault(int(sel[7:].split('-')[0]))
        elif sel.startswith('excite'):
            idx=int(sel[6:].split('-')[0])
            sample=attack(idx,frames(256,21095))
        elif sel.split('-')[0].isdigit():
            parent,child=divmod(int(sel.split('-')[0]),100)
            sample=next(c for i,c in enumerate(training(parent)) if i==child)
        else:
            sample=next(c for c in [*previous(),*controls()] if c.key==sel)
        assert sample.key==sel
        yield sample
        remaining.remove(sel)
    assert not remaining,remaining


if __name__=='__main__':
    folder=sys.argv[1]
    if sys.argv[2]=='keys':
        jobs=named(set(sys.argv[7:]))
    elif sys.argv[2]=='file':
        jobs=named(set(Path(sys.argv[7]).read_text().splitlines()))
    else:
        jobs=candidates(sys.argv[2],int(sys.argv[7]),int(sys.argv[8]))
    test(folder,jobs,*[int(z) for z in sys.argv[3:7]])
