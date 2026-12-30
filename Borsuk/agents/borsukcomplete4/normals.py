"""Only proposes integer normals. arccheck.py does not depend on floating-point trig."""
from math import cos,sin,pi
from pathlib import Path

def vec(units:float)->tuple[int,int]:
    a=units*pi/720
    return round(10**10*cos(a)),round(10**10*sin(a))

def main()->None:
    angles:set[int]=set()
    cat=Path("catalogue.tsv").read_text().splitlines()
    tight=Path("tight.tsv").read_text().splitlines()
    with Path("witnesses.tsv").open("w") as out:
        for x,y in zip(cat,tight,strict=True):
            name,*rest=x.split()
            gate,l,r,s,_=map(int,rest)
            key,*params=y.split()
            if key!=name:raise ValueError(key)
            _,g,p,left,right=map(int,params[:5])
            sites=[g]*3
            if key=="star-540":
                p,left,right=113,389,436
                sites=[500,525,475]
            else:p*=2;left*=2;right*=2
            print(name,*([gate*5//2]*3),4*l,4*r,*vec(s-.00001),*sites,left,right,*vec(p-.00001),file=out)
            angles.update([4*l,4*r,left,right])
    with Path("angles.tsv").open("w") as out:
        for d in sorted(angles):print(d,*vec(d),file=out)

if __name__=="__main__":main()
