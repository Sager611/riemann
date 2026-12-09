"""Discriminate the necessary Boolean cap-centre relaxation, not row 3 itself."""

from fractions import Fraction
from itertools import combinations
from pathlib import Path
from sys import argv
import json
import numpy as np
from numpy.typing import NDArray

Arr = NDArray[np.float64]
Ray = tuple[int, ...]
C = Fraction(433, 625)
GAMMA = 1-2*C*C
MASKS = tuple(a for a in range(1,127) if a.bit_count() <= 3)


def leq(a: Ray, b: Ray, t: Fraction) -> bool:
    aa = sum(x*x for x in a)
    bb = sum(x*x for x in b)
    ab = sum(x*y for x,y in zip(a,b,strict=True))
    p,q = t.numerator,t.denominator
    if ab < 0 <= p:
        return True
    if p < 0 <= ab:
        return False
    val = ab*ab*q*q-p*p*aa*bb
    return val >= 0 if ab < 0 else val <= 0


def check(rays: dict[int, Ray]) -> None:
    if set(rays) != set(MASKS) or any(len(v)!=7 or sum(v)!=0 or not any(v) for v in rays.values()):
        raise ValueError('bad Boolean rays')
    full = rays | {127-a: tuple(-c for c in v) for a,v in rays.items()}
    for (a,u),(b,v) in combinations(full.items(),2):
        if a&b and not leq(tuple(-x for x in u),v,C):
            raise ValueError(f'cap overlap {a} {b}')
        if not a&b and not leq(u,v,-GAMMA):
            raise ValueError(f'cap disjointness {a} {b}')


def unit(x: Arr) -> Arr:
    x = x-np.mean(x,axis=1,keepdims=True)
    return x/np.linalg.norm(x,axis=1,keepdims=True)


def main() -> None:
    singles = np.array([a.bit_count()==1 for a in MASKS])
    inc = np.array([[(a>>i)&1 for i in range(7)] for a in MASKS], dtype=np.float64)
    start = unit(inc)
    ma = np.array(MASKS, dtype=np.int64)
    inter = ma[:,None] & ma
    nested = (inter==ma[:,None]) | (inter==ma)
    c = float(C)-.0002
    g = float(GAMMA)+.0002
    low = np.where(nested,g,-c)
    high = np.where(inter==0,-g,c)
    np.fill_diagonal(low, -2.)
    np.fill_diagonal(high, 2.)
    rng = np.random.default_rng(7312)
    best = np.inf
    for rep in range(12):
        v = unit(start + rng.normal(0,rng.choice([.06,.14,.3]),start.shape))
        v[singles] = start[singles]
        meter = np.zeros_like(v)
        speed = np.zeros_like(v)
        for i in range(1,4001):
            gram = v@v.T
            diff = np.maximum(gram-high,0)+np.minimum(gram-low,0)
            gap = float(np.max(np.abs(diff)))
            best = min(best,gap)
            if gap < .0001:
                data: dict[int, Ray] = {}
                for a,w in zip(MASKS,v,strict=True):
                    ray = tuple(round(float(b)*1000000) for b in w[:6])
                    data[a] = ray+(-sum(ray),)
                check(data)
                p = Path(__file__).with_name('boolean063.json')
                p.write_text(json.dumps(data,indent=1)+'\n', encoding='ascii')
                print(f'VERIFIED rank ≤6 necessary centres; rep {rep}, iter {i}')
                return
            dx = diff@v
            dx -= np.mean(dx,axis=1,keepdims=True)
            dx -= np.sum(dx*v,axis=1,keepdims=True)*v
            meter = .9*meter+.1*dx
            speed = .999*speed+.001*dx*dx
            step = .01 if i<1500 else .004
            v = unit(v-step*meter/(np.sqrt(speed)+1e-8))
            v[singles] = start[singles]
    print(f'Numerical failure only: best violation {best:.8f}')


def replay(path: Path) -> None:
    rows: dict[str, list[int]] = json.loads(path.read_text(encoding='ascii'))
    if not isinstance(rows, dict) or any(not isinstance(v, list) or any(type(x) is not int for x in v)
                                        for v in rows.values()):
        raise ValueError('expected only integer arrays')
    rays = {int(k): tuple(v) for k,v in rows.items()}
    if len(rays) != len(rows):
        raise ValueError('aliased subset mask')
    check(rays)
    print('VERIFIED exact pairwise Boolean cap-centre relaxation at 23/25')


if __name__ == '__main__':
    if len(argv) == 3 and argv[1] == '--check':
        replay(Path(argv[2]))
    elif len(argv) == 1:
        main()
    else:
        raise ValueError('usage: boolean_caps.py [--check JSON]')
