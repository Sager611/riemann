from block import Model,RADII,N,triangle,rotate,pi
import numpy as np
for code,ex in [(333,0),(322,1)]:
    r=RADII[code]
    model=Model(r,triangle(r,bool(ex)),[N,rotate(2*pi/3),rotate(-2*pi/3)],.00001)
    for j in range(3):
        d,h,z=model.run(134+j)
        print(code,j,d,h,flush=True)
        if h>=-1.e-6 and d>.99995:
            np.savetxt(f"work/{code}.triple",z)
            break
