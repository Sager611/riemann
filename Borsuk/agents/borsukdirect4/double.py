"""Two phase tests, with free compatible sites or a shared list."""
from block import Model,RADII,N,triangle,rotate,A,pi
import numpy as np

def combined(r:float,p:A,axes:list[A],slack:float)->Model:
    m=Model(r,p,axes,slack)
    return m

def main()->None:
    for code,ex in [(333,0),(322,1)]:
        r=RADII[code]
        p=triangle(r,bool(ex))
        for deg,g,f in [(60,1,1),(120,1,1),(180,1,1),(0,-1,1),(0,1,-1),(90,-1,-1)]:
            model=combined(r,p,[N,rotate(deg*pi/180,g,f)],.00001)
            top=0.
            for j in range(3):
                d,h,z=model.run(134+j)
                print(code,deg,g,f,j,d,h,flush=True)
                if h>=-1.e-7 and d>top:
                    top=d
                    np.savetxt(f"work/{code}-{deg}-{g}-{f}.two",z)
                if top>.9999999:break
if __name__=="__main__":main()
