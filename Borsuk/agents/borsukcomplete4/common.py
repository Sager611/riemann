"""Intersect width/gate masks across the seed list; rank by successful sample count."""
from pathlib import Path
import sys
import numpy as np
from numpy.typing import NDArray

def intersect(ratio:int)->None:
    names=Path("seeds.txt").read_text().splitlines()
    def read(name:str)->NDArray[np.bool_]:
        txt=Path(f"work/{name}.{ratio}").read_text().replace("\n","")
        return (np.frombuffer(txt.encode(),np.uint8)==49).reshape(21,51,51)[:,:,::-1]
    ok=np.stack([read(n) for n in names])
    cnt=ok.sum(axis=0)
    print(ratio,"max",cnt.max(),"all",int((cnt==30).sum()))
    for cutoff in (30,int(cnt.max())):
        cells=np.argwhere(cnt==cutoff)
        if len(cells)==0:continue
        for g,l,r in sorted(cells,key=lambda t:abs(t[0]-5)+abs(t[1]-30)+abs(t[2]-30))[:3]:
            print((190+2*g)/400,l+70,r+70,"fails",[name for name,x in zip(names,ok[:,g,l,r],strict=True) if not x])
        if cutoff==30:break
    print("best individual",ok.any(axis=(1,2,3)).sum(),"common radius",ok.any(axis=(2,3)).sum(axis=0).max())
    if not (cnt==30).any():
        first=np.unravel_index(cnt.argmax(),cnt.shape)
        uncovered=~ok[(slice(None),*first)]
        left=ok[uncovered].sum(axis=0)
        second=np.unravel_index(left.argmax(),left.shape)
        print("union",cnt.max()+left.max(),first,second)

if __name__=="__main__":
    for threshold in sys.argv[1:]:intersect(int(threshold))
