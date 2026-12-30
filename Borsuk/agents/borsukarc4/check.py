"""Arithmetic of the six rings, exact in the contact Gram matrix. python -O safe."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from typing import NamedTuple

class Row(NamedTuple):
    x: int
    y: int
    r: int
    k: int

P = [Row(10000,0,0,0),Row(0,10000,0,1),Row(-10000,-10000,0,2)]
R = {
    "H0": Row(5001,5000,8659,0),
    "H1": Row(5000,5001,8659,1),
    "L0": Row(1,-6800,4200,0),
    "L1": Row(-6800,1,4200,1),
    "A": Row(8340,0,4200,0),
    "M": Row(1,-6400,5500,0),
}
R.update({f"P{j}":p for j,p in enumerate(P)})
S=10000**2
T=3*9485**2

def plane(a:Row,b:Row)->int:
    x,y=a.x-b.x,a.y-b.y
    return x*x+y*y-x*y

def require(test:bool,where:str)->None:
    if not test:raise ArithmeticError(where)

def metric()->None:
    z=Row(0,0,0,0)
    for n,a in R.items():
        require(plane(a,z)+a.r*a.r<=S-int(not n.startswith("P")),n)
        for j,b in enumerate(P):
            if a.k!=j:require(plane(a,P[a.k])<plane(a,b),n)
    for i,j in combinations_with_replacement(R,2):
        a,b=R[i],R[j]
        d=plane(a,b)+(a.r+b.r)**2
        require(d<=3*S,f"{i} {j} d²={Q(d,S)}")
    for i,j,c in [("H0","H0",-809),("H1","H1",-809),("H0","L0",-1000),("H1","L1",-1000),("A","L1",-173),("H0","M",-766)]:
        a,b=R[i],R[j]
        d=Q(plane(a,b)+a.r*a.r+b.r*b.r)-Q(2*c*a.r*b.r,1000)
        require(d>T,f"{i} {j}")
        print(i,j,"squared lower",d/S)
    x=Q(314159,1800000)
    y=Q(314160,450000)
    require(x-x**3/6>Q(173,1000),"sin 10")
    require(1-y**2/2+y**4/24-y**6/720>Q(766,1000),"cos 40")
    print("compatible and strict")

if __name__=="__main__":metric()

def free()->None:
    for group in (("P2","L0","L1","M"),("P0","A","H0","H1"),("P1","H0","H1")):
        for i,j in combinations_with_replacement(group,2):
            a,b=R[i],R[j]
            d=plane(a,b)+a.r*a.r+b.r*b.r
            if not (i.startswith("H") and j.startswith("H")):d+=2*a.r*b.r
            require(4*d<=9*S,i+j)
    print("free ratio ≤ sqrt(3)/2")

if __name__=="__main__":free()

