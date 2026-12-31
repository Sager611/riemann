"""Eight-frame numerical test at the actual threshold, both triangle shapes."""
from block import rotate,pi,Model,RADII,triangle
from penalty import run
for code in RADII:
    for ex in (0,1):
        m=Model(RADII[code],triangle(RADII[code],bool(ex)),[rotate(j*pi/2,g) for g in (1,-1) for j in range(4)],1.e-5)
        for j in range(6):
            d,h,z=run(m,200+j,1500)
            print(code,ex,j,d,h,flush=True)
            if d<1.e-11:raise SystemExit
