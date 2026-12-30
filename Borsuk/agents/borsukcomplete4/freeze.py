"""Snap non-core points slightly inwards, validate all pairs and archive."""
from pathlib import Path
from math import isqrt
import gzip
import subprocess as sp
import sys
import shutil
from core import core,WORK

S=10**8
FILES=Path("data")
def snap(raw:Path,k:int)->bytes:
    lines=[]
    for i,row in enumerate(raw.read_text().splitlines()):
        f=S if i<k else S-48
        lines.append(" ".join(str(round(float(x)*f)) for x in row.split())+"\n")
    return "".join(lines).encode()

def save(stem:str)->None:
    k=len(core(stem.split("-")[0]))
    src=WORK/(stem+".pts")
    out=WORK/(stem+".grid")
    out.write_bytes(snap(src,k))
    FILES.mkdir(exist_ok=True)
    (FILES/(stem+".gz")).write_bytes(gzip.compress(out.read_bytes(),mtime=0))
    for lab in sorted(WORK.glob(stem+"-*.col")):
        result=sp.check_output(["work/audit",str(out),str(lab),str(k)],text=True)
        n,w,diam,_=map(int,result.split())
        hi=isqrt(w//3)+1
        shp=int(lab.with_suffix(".n").read_text())
        if hi>shp*10000+200 or diam>3*S*S+20*S:raise ArithmeticError(stem)
        print(stem,n,shp,hi,flush=True)
        shutil.copyfile(lab,FILES/lab.name)

if __name__=="__main__":
    for name in sys.argv[1:]:save(name)
