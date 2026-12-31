"""Light screening panel. All functions use common frame seeds; only fresh panels estimate error."""
import sys
import time
from collections.abc import Iterator
from pathlib import Path

import numpy as np

from cases import archive, blockers, controls, paired, previous
from core import WORK, Case, compute, frames, headers, summary


def allcases(group: str) -> Iterator[Case]:
    if group=='archives':
        yield from archive()
        return
    if group=='grid':
        yield from previous()
        yield from controls()
        return
    if group=='fixtures':
        yield from blockers()
        return
    if group=='dense':
        for c in [*previous(),*controls(),*blockers()]:
            r=float((c.x*c.x).sum(1).max())
            if not c.invalid and r>.27:
                yield paired(c,1024,27)
        return
    raise ValueError(group)


def screen(group: str,N: int,seed: int) -> None:
    g=frames(N,seed)
    t0=time.monotonic()
    target=WORK/f'{group}.tsv'
    n=0
    with target.open('w') as f:
        print('key','count','radius2',*headers(),sep='\t',file=f)
        for c in allcases(group):
            r=float((c.x*c.x).sum(1).max())
            row=compute(c,g)
            print(c.key.replace(' ','_'),len(c.x),f'{r:.8f}',*(f'{x:.7f}' for x in summary(row)),sep='\t',file=f,flush=True)
            n+=1
            if n%20==0:
                print(group,n,c.key,round(time.monotonic()-t0,1),flush=True)
    print(group,n,'done',round(time.monotonic()-t0,1),flush=True)


def aggregate(paths: list[Path],lo: float=.31398,hi: float=.36601) -> None:
    rows=[]
    for path in paths:
        data=path.read_text().splitlines()
        heads=data[0].split('\t')
        rows.extend(s.split('\t') for s in data[1:])
    rows=[r for r in rows if lo<=float(r[2])<=hi and not r[0].startswith('invalid')]
    if not rows:
        return
    data0=np.array([r[3:] for r in rows],float)
    print(len(rows),'cases')
    for j in np.argsort(data0.max(0)):
        i=int(data0[:,j].argmax())
        print(heads[j+3],rows[i][0],round(data0[i,j],4),round(np.median(data0[:,j]),4))


if __name__=='__main__':
    if sys.argv[1]=='rank':
        aggregate([WORK/f'{group}.tsv' for group in sys.argv[2:]])
    else:
        for param in sys.argv[3:]:
            screen(param,int(sys.argv[1]),int(sys.argv[2]))
