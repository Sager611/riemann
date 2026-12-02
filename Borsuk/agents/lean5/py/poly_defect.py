
import sympy as sp
x0,x1,x2,x3,x4,T = sp.symbols('x0 x1 x2 x3 x4 T')
m = 5+3*T
S = x0+x1+x2+x3+x4
f = (1-(x0**2+x1**2+x2**2+x3**2+x4**2))/2 - T*x0*x1
lhs = sp.expand(m*(2+T-f*m))
A = m*x0-1; B = m*x1-1
C = [m*x-(1+T) for x in (x2,x3,x4)]
rhs = sp.expand(sp.Rational(1,2)*(A**2+B**2+sum(c**2 for c in C)) + T*A*B)
diff = sp.expand(lhs-rhs)
# diff should vanish modulo S-1: divide by (S-1)
q, rem = sp.reduced(diff, [S-1], x0,x1,x2,x3,x4,T)
print('quotient', sp.factor(q[0]))
print('rem', sp.simplify(rem))

