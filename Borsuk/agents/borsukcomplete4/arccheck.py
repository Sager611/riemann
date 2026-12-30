"""Exact certified adjacent-arc rule on every archived sample."""
from fractions import Fraction as F
import gzip
from math import isqrt
from pathlib import Path
import subprocess as sp
from certify import D,Point,S,V,require,seed,sign,star,ds,P

Vec=tuple[int,int]
Templates={(510,105,103),(430,108,109),(510,100,100)}
def turn(u:Vec,w:Vec)->Vec:
    a,b=u
    x,y=w
    return a*x-b*y,a*y+b*x

def nearest(z:V)->int:
    dis=[ds(z,q) for q in P]
    k=0
    for j in (1,2):
        a,b=dis[j]
        c,d=dis[k]
        if sign(a-c,b-d)<0:k=j
    return k

def label(row:Point,index:int,name:str,gates:list[int],axes:list[Vec],hard:list[V],central:int)->int:
    x,y,u,v=row
    core=name.split("-")[0]
    special=index<len(hard) and core=="star"
    if index<3:return index
    if core.startswith("lens") and index<(14 if core=="lens13" else 20):
        require(min(gates)>100)
        return 0 if index==3 else (2 if index<(9 if core=="lens13" else 12) else 1)
    k=0 if x>=0 and 3*x*x>=y*y else (1 if y>=0 else 2)
    if core=="nine" and index<12:k=1 if index<6 else 0
    if special:k=nearest(hard[index])
    elif x==y==0:k=central
    gate=gates[k]
    if special:
        a,b=hard[index][2]
        c,d=hard[index][3]
        eligible=sign(a*a+3*b*b+c*c+3*d*d-F(gate,1000)**2,2*(a*b+c*d))>=0
    elif (core=="nine" and index<12) or (core=="balanced" and index<5):
        eligible=4*gate**2<=3*10**6
    else:eligible=u*u+v*v>=(gate*(S//1000))**2
    if not eligible:return k
    signs=[]
    for a0,b0 in axes:
        if special:
            a,b=hard[index][2]
            c,d=hard[index][3]
            signs.append(sign(a0*c-b0*a,a0*d-b0*b))
        elif core=="nine" and index<12:
            a,b=P[(index-3)%3][0]
            c,d=P[(index-3)%3][1]
            signs.append(sign(a0*c-b0*a,a0*d-b0*b))
        else:signs.append(a0*v-b0*u)
    # Both closed at the start and open at the end; width < pi.
    for j in (0,1):
        if signs[j]>=0 and signs[j+1]<0:return j+3
    return k

def main()->None:
    hard=star()
    options:dict[int,Vec]={}
    for line in Path("angles.tsv").read_text().splitlines():
        deg,x,y=map(int,line.split())
        require(y>0)
        options[deg]=x,y
    require(len(options)==len(Path("angles.tsv").read_text().splitlines()))
    base=Path("work/check.grid")
    col=Path("work/arc.col")
    lines=Path("witnesses.tsv").read_text().splitlines()
    require([ln.split()[0] for ln in lines]==Path("seeds.txt").read_text().splitlines())
    for line in lines:
        name,*fields=line.split()
        raw=gzip.decompress((D/(name+".gz")).read_bytes())
        rows=[tuple(map(int,row.split())) for row in raw.splitlines()]
        require(len(rows)==16384)
        k=seed(name.split("-")[0],rows,hard)
        base.write_bytes(raw)
        nums=list(map(int,fields))
        require(len(nums)==14)
        results:list[int]=[]
        for offset in (0,7):
            a,b,c,l,r,x,y=nums[offset:offset+7]
            require(x*x+y*y>0 and min(a,b,c)>100 and max(a,b,c)<=1000)
            if offset==0:require(a==b==c and (a,l//4,r//4) in Templates and l%4==r%4==0)
            q=(x,y)
            w=turn(q,options[l])
            axes=[q,w,turn(w,options[r])]
            central=int(offset==7 and name!="star-540")
            labels=[label(row,i,name,[a,b,c],axes,hard,central) for i,row in enumerate(rows)]
            col.write_text("".join(map(str,labels))+"\n")
            ans=sp.check_output(["work/audit",str(base),str(col),str(k)],text=True)
            count,m,_,_=map(int,ans.split())
            require(count==16384)
            bound=isqrt(m//3)+1
            require(bound<=(94850000 if offset==0 else 93990000))
            results.append(bound)
        print(name,*results,flush=True)

if __name__=="__main__":main()
