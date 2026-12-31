"""An exact positive stress and an alternative successful classifier on the very same five sites."""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
from check import require

def main()->None:
    row=Path("family.tsv").read_text().splitlines()[0]
    m=[int(Q(t)*10**9) for t in row.split()]
    require(len(m)==20 and all(Q(t)*10**9==z for t,z in zip(row.split(),m,strict=True)),"integer rows")
    u=[(m[i+2],m[i+3]) for i in range(0,20,4)]
    i,j=0,2
    v=(u[j][0]-u[i][0],u[j][1]-u[i][1])
    normal=(-v[1],v[0])
    support=[a*normal[0]+b*normal[1] for a,b in u]
    require(support[i]==support[j]==max(support),"exposed edge")
    require(min(support)<max(support),"two levels")
    print("exposed",i,j,normal,support)
    # Use a rational half-angle rotation, 1 for the quarter turn.
    for t in range(-20,21):
        c=100-t*t
        s=20*t
        val=[(a*c-b*s)*normal[0]+(a*s+b*c)*normal[1] for a,b in u]
        if val.count(max(val))>1 or val.count(min(val))>1:continue
        pos=val.index(max(val));neg=val.index(min(val))
        # planar contacts at zero offsets from their three unweighted directions
        dirs=[]
        for a,b in [(2,0),(-1,1),(-1,-1)]:
            # p has twice-coordinates (a,b sqrt3). Enclose sqrt3 to 10^-8.
            lo=isqrt(3*10**16)
            q=[a*10**8*m[4*h]+b*lo*m[4*h+1] for h in range(5)]
            k=q.index(max(q))
            require(min(q[k]-z for h,z in enumerate(q) if h!=k)>2*10**9,"contact")
            dirs.append(k)
        if len(set(dirs))==3:
            print("rotation",t,"/10",dirs,pos,neg)
            return
    raise ArithmeticError("no classifier")

if __name__=="__main__":main()
