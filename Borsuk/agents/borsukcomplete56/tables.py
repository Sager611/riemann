"""Report bounds (floor lower, ceiling upper) and rotation counts from verified rows."""
from collections import defaultdict
from math import isqrt, sqrt
from statistics import median
from seeds import M,ROOT,Case
from verify import Level,unpack

def lower(c: Case,v: Level) -> int:
    return max(isqrt(v.lower),8999970 if c.name=='far' and v.n>=859 else 0)


def ceil(d: int) -> int:
    return isqrt(d-1)+1


def report() -> None:
    data: dict[tuple[int,int],list[tuple[Case,Level]]]=defaultdict(list)
    with (ROOT/'TABLE.tsv').open('w') as f:
        print('n','m','r','name','mode','seed','N','clique','lower','upper','fan','good99999','good9999','good995',sep='\t',file=f)
        for z in unpack():
            c=z.c
            for v in z.levels:
                if z.size>8192 and v.n!=z.size:
                    continue
                data[c.n,v.n].append((c,v))
                print(c.n,c.m,str(c.r),c.name,c.mode,c.seed,v.n,isqrt(v.lower),lower(c,v),
                      ceil(v.upper),ceil(v.fixed),v.g1,v.g2,v.g3,sep='\t',file=f)
    for (n,N),rows in sorted(data.items()):
        w=[(c,v) for c,v in rows if c.m>0]
        analytic=[(c,v) for c,v in rows if c.m==0]
        fan=sqrt((1+([1/sqrt(2),.75][n-5]))/2)
        print(n,N,len(w),'worst free',*( (c.key,ceil(v.upper),lower(c,v)) for c,v in sorted(w,key=lambda a:-a[1].upper)[:2]))
        print('rotation',min(v.g1 for _,v in w),min(v.g2 for _,v in w),median(v.g2 for _,v in w),min(v.g3 for _,v in w),
              min(w,key=lambda a:a[1].g2)[0].key)
        for b in (True,False):
            group=[v for c,v in analytic if (c.name=='ball')==b]
            print('ball' if b else 'smooth',*(round(x,6) for x in
                  (fan-max(sqrt(v.fixed)/M for v in group),fan-min(sqrt(v.fixed)/M for v in group),
                   fan-max(sqrt(v.upper)/M for v in group),fan-min(sqrt(v.upper)/M for v in group))))
        for side in ('low','high'):
            band=[v for c,v in w if (float(c.r)<(.30 if n==5 else .29) if side=='low'
                   else float(c.r)>=(.4065 if n==5 else .42777))]
            if band:
                print('band',side,max(isqrt(v.lower) for v in band),max(ceil(v.upper) for v in band))
        print('clique max',max(isqrt(v.lower) for _,v in w))


if __name__=='__main__':
    report()
