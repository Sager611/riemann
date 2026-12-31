from block import Model,RADII,N,triangle,rotate,pi
import numpy as np
for code,ex in [(333,0),(322,1)]:
    r=RADII[code]
    model=Model(r,triangle(r,bool(ex)),[N,rotate(pi/2),rotate(pi),rotate(3*pi/2)],.00001)
    for j in range(3):
        d,h,z=model.run(134+j)
        print(code,j,d,h,flush=True)
        if h>=-1.e-6 and d>.99995:
            np.savetxt(f"work/{code}.quad",z)
            break
