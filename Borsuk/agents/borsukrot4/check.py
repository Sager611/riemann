"""Exact checks of decimal inequalities and contact directions in Review A."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError('Assertions required')
lo,hi,r = F('.30712'),F('.30713'),F('.363')
assert (1/hi-2)**2 < F(36**2*2,53*31) < (1/lo-2)**2
a,b,c = F('.03220'),F('.16711'),F('.02173')
k,h = F('.08511'),F('.31477')
x,y = F('.24668'),F('.45614')
assert F('.0228')**2*109 < lo-F(1,4) < r-F(1,4) < a*a*109
assert r < min(b*b*13,c*c*769)
assert 5*hi < k*k*212 and F('.314')**2*31 < 10*lo < 10*hi < h*h*31
assert hi*21 < min(x*x*106,y*y*31)
assert 2*r+max(48*a*b,390*a*c,28*b*c) < F('.999')
assert r+hi+max(x+30*k*a,178*k*c) < F('.9994')
assert r+hi+max(y-20*F('.314')*F('.0228'),6*h*b,24*h*c) < F('.986')
assert -10*99+3*214+12*29 == 3*99+2*214-25*29 == 0
print('Decimal inequalities and positive dependence passed.')
