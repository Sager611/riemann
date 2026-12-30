"""Pack or replay one-label-per-point certificates and exact lower witnesses."""
from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
import gzip
from hashlib import sha256
import json
from pathlib import Path
import subprocess as sp
import sys
import numpy as np
from seeds import M,ROOT,Case,I,Q,audit,core,helm

WORK = ROOT/'work'
ARCHIVE = ROOT/'bounds.json.gz'


@dataclass
class Level:
    n: int
    diameter: int
    lower: int
    upper: int
    fixed: int
    g1: int
    g2: int
    g3: int
    ids: list[int]
    labels: str


@dataclass
class Record:
    c: Case
    fixed: int
    frames: int
    budget: int
    levels: list[Level]
    digest: str
    witness: list[list[list[int]]]

    @property
    def size(self) -> int:
        return self.levels[-1].n


def unpack() -> Iterator[Record]:
    for fields,k,f,b,t,digest,points in json.loads(gzip.decompress(ARCHIVE.read_bytes())):
        n,r,m,name,mode,seed,h=fields
        yield Record(Case(n,Q(r),m,name,mode,seed,Q(h)),k,f,b,[Level(*z) for z in t],digest,points)


def pack() -> None:
    data=[]
    for src in ('main','large'):
        for file in sorted((WORK/src).glob('*.gz')):
            fields,k,f,b,t,p=json.loads(gzip.decompress(file.read_bytes()))
            digest=sha256(np.array(p,dtype='<i4').tobytes()).hexdigest()
            if fields[3]=='join':
                # Farthest-first may miss the original clique in a denser cloud.
                assert k==fields[0]+2
                val=min(sum((a-b)**2 for a,b in zip(u,w,strict=True))
                        for i,u in enumerate(p[:k]) for w in p[:i])
                for row in t:
                    if row[2]<val:
                        row[2]=val
                        row[-2]=list(range(k))
            data.append([fields,k,f,b,t,digest,[[p[i] for i in row[-2]] for row in t]])
    ARCHIVE.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))


def far(y: I,n: int) -> None:
    # Rounded old coordinates and new pole agree to .51 lattice units with
    # (M-20)*the exact positions. Test by squaring rational inequalities.
    doc=json.loads((ROOT.parent/'rows58/cert/far090.json').read_text())
    assert Q(doc['T2'])==Q(809999,10**6) and doc['N_core']==858
    p=[[Q(a) for a in v] for v in doc['points']]
    assert len(p)==855
    for v in p:
        assert len(v)==5 and Q(19,100)<sum(a*a for a in v)<=Q(1,3)
    assert Q(2,3)+Q(19,100)>Q(doc['T2'])
    def test(value: int,q: Q) -> None:
        # q is signed squared coordinate.
        if q==0:
            assert value==0
        else:
            assert value*q>0
            assert (abs(value)-Q(51,100))**2<=abs(q)*(M-20)**2<=(abs(value)+Q(51,100))**2
    zero=Q(0)
    signs=[[zero,Q(1,3),zero,zero,zero],
           [-Q(1,4),-Q(1,12),zero,zero,zero],
           [Q(1,4),-Q(1,12),zero,zero,zero]]
    signs.extend([[v*abs(v) for v in row] for row in p])
    if n==6:
        signs=[row+[Q(1,24)] for row in signs]
        signs.insert(3,[zero]*5+[-Q(3,8)])
    for i,coords in enumerate(signs):
        for j,q in enumerate(coords):
            test(int(y[i,j]),q)
    assert (M-20)**2*Q(doc['T2'])>(8999970+Q(26,10))**2


def check(z: Record,full: bool) -> None:
    c=z.c
    assert 5<=c.n<=6 and z.frames==512 and z.size in (8192,32768)
    assert [v.n for v in z.levels]==[512,2048,8192,32768][:len(z.levels)]
    # Independently inspect all K+1 point lower witnesses.
    for v,p in zip(z.levels,z.witness,strict=True):
        x=np.array(p,dtype=np.int64)
        assert x.shape==(c.n+2,c.n) and len(set(v.ids))==c.n+2
        assert min(v.ids)>=0 and max(v.ids)<v.n
        assert np.all((-M<=x)&(x<=M))
        assert 0<=v.g3<=v.g2<=v.g1<=z.frames
        assert v.lower==min(sum((a-b)**2 for a,b in zip(u,w,strict=True))
                            for i,u in enumerate(p) for w in p[:i])
        assert v.lower<=v.upper<=v.fixed<=v.diameter<=(M-14)**2
        assert len(v.labels)==v.n and set(v.labels)<=set('0123456'[:c.n+1])
        audit(x,c)
    if not full:
        return
    p=core(c,z.size)
    assert len(p)==z.fixed
    with (WORK/'input').open('wb') as fp:
        p.tofile(fp)
        np.stack((helm(c.n+1),helm(c.n+1))).tofile(fp)
    cap=int(c.r*M*M)
    sp.run([str(WORK/f'run{c.n}'),str(z.size),str(len(p)),str(c.mode),str(c.seed),
            str(cap),'1','0',str(z.size+1)],cwd=WORK,check=True)
    cloud=(WORK/'cloud').read_bytes()
    assert sha256(cloud).hexdigest()==z.digest, c.key
    x=np.frombuffer(cloud,dtype='<i4').reshape(z.size,c.n).astype(np.int64)
    audit(x,c)
    if c.name=='far':
        far(x,c.n)
    lines=[f'{c.n} {z.size} {z.fixed} {cap}']
    for v,pts in zip(z.levels,z.witness,strict=True):
        assert np.array_equal(x[v.ids],pts)
        if c.name=='far' and v.n>=z.fixed:
            assert v.upper>=8999970**2
        lines.append(f'{v.n} {v.diameter} {v.upper} {v.labels}')
    sp.run([str(WORK/'check')],input='\n'.join(lines)+'\n',text=True,cwd=WORK,check=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    if '--pack' in sys.argv:
        pack()
    checked=0
    for item in unpack():
        check(item,'--full' in sys.argv)
        checked+=1
        if checked%25==0:
            print(checked,flush=True)
    print('checked',checked,'records')
