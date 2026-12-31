"""Pairwise analytic arc estimate via the 0/1 and 2/4 direction contradictions."""
from fractions import Fraction as Q
from pathlib import Path
row=Path("../borsukarc4/family.tsv").read_text().splitlines()[0].split()
w=[list(map(Q,row[j:j+4])) for j in range(0,20,4)]
def require(y:bool)->None:
    if not y:raise ArithmeticError
for i,j,z in [(0,1,Q(171,1000)),(2,4,Q(134,1000))]:
    a,b,c,d=[x-y for x,y in zip(w[i],w[j],strict=True)]
    require(a*a+b*b<z*z*(c*c+d*d))
    print(i,j,z)
    for k in (Q(1,2),Q(7,10),Q(4,5),Q(9,10),Q(1)):
        ratio=2*z/k
        print("sin",k,"height upper",float(ratio),"projected length² lower",float(Q(9999,10000)**2-ratio**2))
