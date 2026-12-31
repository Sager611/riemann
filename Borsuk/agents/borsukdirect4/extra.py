"""Cross-test the exact obstruction witnesses and the C corpus; save numerical ratios."""
from pathlib import Path
from contextlib import chdir
import subprocess as sp
import sys
import numpy as np
from corpus import triangle,RADII,A
sys.path.insert(1,"../borsukarc4")
from core import cases,core

def save(key:str,x:A)->None:
    np.savetxt(f"work/{key}.pts",x,fmt="%.17g")
    sp.run(["work/direct",key],check=True)
for path in ("blocks","multi"):
    for n,line in enumerate(Path(path+".tsv").read_text().splitlines()):
        num=list(map(int,line.split()))
        code=num[0]
        x=np.array(num[4 if path=="blocks" else 2:]).reshape(-1,4)/1.e10
        save(f"{code}-{path}-{n}",np.vstack((triangle(RADII[code],code==322),x)))
with chdir("../borsukarc4"):
    old={key:np.array(core(key))/np.sqrt(3.) for key in cases()}
for key,pts in old.items():save(f"333-{key}",pts)
