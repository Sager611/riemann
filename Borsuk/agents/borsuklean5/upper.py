"""Candidate higher-radius cells. Inputs: Xiang's interval boxes and separators.
Production geometry is checked independently in Lean, including extreme points.
"""
from fractions import Fraction as F
from math import gcd, isqrt
from pathlib import Path
import json
import sys
import make_bills as mb

root = Path(__file__).parent
type V = tuple[int, ...]
type Hull = dict[V,int]
Q = 10**8
G = 10**5


def sqrt(n: F, high: int = 1) -> F:
    return F(isqrt(int(10**28*n))+high,10**14)


def floor(x: F) -> int:
    return (Q*x)//1


def forms(l: F, u: F, a: F, b: F, tab: list[mb.Cost]) -> list[list[int]]:
    g = 1-2*l
    s0 = l-b*b
    d = F(3,8)-s0
    s = 16*d/(1-8*d)
    mu = min(F(1,5), g/2+b*b/(g+2*b*b))
    t = a*(1/mu-1)
    y = sqrt(u-t*t)
    n = min(s,g*(1+sqrt(u)/a)-1)
    z = min(sqrt(F(3,4))*y, (g/mu-1)/(4*sqrt(F(2),0))+sqrt(F(3,4))*y*(1-sqrt(1-n,0)))
    rem = 1-sqrt(1-n,0)
    inv = 1/sqrt(1-n,0)
    loss = F(1)
    ratios: list[F] = []
    for i in range(1,7):
        loss *= F(3-2*i,2*i)
        ratios.append(loss*(s/4)**i/12)
        rem -= abs(loss)*n**i
        inv -= abs(loss)*2*i*n**(i-1)
    result: list[list[int]] = []
    coeff = tuple(int(1.0e20*r) for r in ratios)
    for k in range(1,4):
        row: list[int] = []
        for j in range(1,4):
            i = 3*(k-1)+j-1
            r, entries, _ = max(tab, key=lambda x: mb.dot(coeff,x[1][i])/x[0])
            cost = sum(w*v for w,v in zip(entries[i],ratios,strict=True))/r
            err = sqrt(F(j*(4-j),4))*(sqrt(F(1,k)-F(1,4))*rem+n*inv/4)
            cap = F(j,4)-F(max(k+j-4,0),k)-cost-err
            row.append(floor(cap*sqrt(F(2),int(cap<0))))
        result.append([*row,0,floor(s0-1)])
    dy = F(76 if u<=F(367,1000) else 79,100)*(b-a)
    result.append([0,0,0,floor(-a-b),floor(-min(u-a*a,F(36384,10**5))-dy)-1])
    result.append([floor(-sqrt(F(3))*y),floor(-2*y),floor(-2*z),floor(-2*t-a-b),floor(l-1+a*a+2*t*a-dy)-1])
    return result


def add(v: Hull, form: V, n: int) -> Hull:
    new: Hull = {}
    left: list[tuple[V,int,int]] = []
    right: list[tuple[V,int,int]] = []
    for p,m in v.items():
        d = mb.dot(form,p)
        if d <= 0:
            new[p] = m | (1 << n if not d else 0)
        if d:
            (left if d < 0 else right).append((p,m,d))
    for p,m,s in left:
        for q,o,t in right:
            shared = m & o
            if shared.bit_count() < 3 or sum(a & shared == shared for a in v.values()) != 2:
                continue
            x = tuple(t*i-s*j for i,j in zip(p,q,strict=True))
            d = gcd(*x)
            z = tuple(i//d for i in x)
            new[z] = new.get(z,0) | shared | (1 << n)
    return new


def bary(v: V) -> V:
    x,y,z,t,d = v
    return (3*x+2*y+z,-x+2*y+z,-x-2*y+z,-x-2*y-3*z,4*t)


def extreme(v: Hull, top: bool) -> tuple[V,V] | None:
    pts = list(v)
    p = [(x,tuple(float(i)/(4*x[4]) for i in bary(x))) for x in pts]
    best = 0.99999**2-1.0e-12
    pair = None
    for j,(y,b) in enumerate(p):
        r,s,t,u,w = b
        if top:
            s,u = u,s
        else:
            r,s,t,u = u,t,s,r
        for x,(a,c,d,e,f) in p[:j+1]:
            z = (r-a)**2+(s-c)**2+(t-d)**2+(u-e)**2+(w-f)**2
            if z > best:
                pair = x,y
                best = z
    return pair


def solve(fs: list[list[int]], plane: V, top: bool) -> list[int] | None:
    v: Hull = {tuple([10 if i&(1<<k) else -8 if k == 3 else 0 for k in range(4)]+[10]):
               sum(1<<(2*k+int(bool(i&(1<<k)))) for k in range(4)) for i in range(16)}
    v = add(v, tuple(-x for x in plane) if top else plane,8)
    cuts: list[int] = []
    used: set[V] = set()
    for _ in range(80):
        pair = extreme(v,top)
        if pair is None:
            return cuts
        count = len(used)
        for p in pair:
            pt = tuple((2*G*x+p[-1])//(2*p[-1]) for x in p[:4])
            a,b,c,t = pt
            u = (3*a+2*b+c,2*a+4*b+2*c,a+2*b+3*c,4*t)
            for i,f in enumerate(fs):
                tangent = tuple(4*G*G*x+Q*y for x,y in
                                zip(f,(*(2*G*k for k in u),-mb.dot(pt,u)),strict=True))
                if tangent not in used and mb.dot(p,tangent)>0:
                    v=add(v,tangent,9+len(used))
                    cuts.extend([i,*pt])
                    used.add(tangent)
        if count == len(used):
            return None
    return None


def main() -> None:
    tab = mb.moments()
    data: list[list[str]] = json.loads((root/'bands.json').read_text())
    for i in range(int(sys.argv[1]),int(sys.argv[2])):
        l,u,a,b = map(F,data[i][:4])
        theta = list(map(F,data[i][4].split()))
        plane = (*map(floor,theta[:3]),-Q,floor(theta[3]+(a+b)/2)-(10000 if i==11 else 0))
        fs = forms(l,u,a,b,tab)
        below = solve(fs,plane,False)
        above = solve(fs,plane,True)
        if below is None or above is None:
            print('failed',i,below is None,above is None,flush=True)
            continue
        row = [[int(a*10**6),int(b*10**6),*plane[:3],plane[4]],
               [0]*9+[int(l*10**6),int(u*10**6)],*fs,below,above]
        (root/f'upper{i}.tmp').write_text(json.dumps(row))
        print('ok',i,len(below)//5,len(above)//5,flush=True)


if __name__ == '__main__':
    main()
