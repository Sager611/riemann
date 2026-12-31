import numpy as np
from block import rotate,pi,Model,RADII,triangle
from penalty import run
for mode in ("8","4x2","2x4"):
    if mode=="8":axes=[rotate(j*pi/4) for j in range(8)]
    elif mode=="4x2":axes=[rotate(j*pi/2,g) for g in (1,-1) for j in range(4)]
    else:axes=[rotate(j*pi,g,f) for g in (1,-1) for f in (1,-1) for j in range(2)]
    r=RADII[333]
    m=Model(r,triangle(r,False),axes,1.e-5)
    for j in range(16):
        d,h,z=run(m,200+j,1500)
        print(mode,j,d,h,flush=True)
        if d<1.e-11:
            np.savetxt(f"work/{mode}.oct",z)
            break
