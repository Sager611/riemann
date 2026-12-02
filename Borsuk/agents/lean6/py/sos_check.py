import sympy as sp
wa, wb, wc, wd, T = sp.symbols('wa wb wc wd T')
S2 = wa**2 + wb**2 + wc**2 + wd**2
lhs = 4*(2+T)*(sp.Rational(1,4)*(3+T)/(2+T) - ((1 - S2)/2 - T*wa*wb))
rhs = ((2+T)*(wa+wb) - 1)**2 + (2+T)*(1-T)*(wa-wb)**2 + (2+T)*(wc-wd)**2
diff = sp.expand((lhs - rhs).subs(wd, 1 - wa - wb - wc))
print('S4 identity residual:', sp.simplify(diff))
# multiplied form used in Lean: (3+T) - 4(2+T)((1-S2)/2 - T wa wb) = rhs  (on sum w = 1)
lhs2 = (3+T) - 4*(2+T)*((1-S2)/2 - T*wa*wb)
print('S4 identity residual (no div):', sp.simplify(sp.expand((lhs2 - rhs).subs(wd, 1 - wa - wb - wc))))
# linear-combination coefficient: lhs2 - rhs = c * (wa+wb+wc+wd-1)
s = wa+wb+wc+wd-1
q, r = sp.div(sp.expand(lhs2 - rhs), s, wd)
print('quotient', sp.factor(q), 'remainder', sp.simplify(r))
# Gram PD at vertices: x'E_v x = 1/2 S^2 + 1/2 sum x^2 + D lam_a lam_b
x0,x1,x2,D = sp.symbols('x0 x1 x2 D')
lam = [-(x0+x1+x2), x0, x1, x2]
PR = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
for v in range(7):
    q = [[0 if a==b else 1 for b in range(4)] for a in range(4)]
    if v>0:
        a,b = PR[v-1]; q[a][b]=q[b][a]=1-D
    E = [[q[0][j+1] if j==k else sp.Rational(1,2)*(q[0][j+1]+q[0][k+1]-q[j+1][k+1]) for k in range(3)] for j in range(3)]
    x = [x0,x1,x2]
    qf = sp.expand(sum(x[j]*E[j][k]*x[k] for j in range(3) for k in range(3)))
    pred = sp.Rational(1,2)*lam[0]**2 + sp.Rational(1,2)*(x0**2+x1**2+x2**2) + (D*lam[PR[v-1][0]]*lam[PR[v-1][1]] if v>0 else 0)
    print(v, sp.simplify(qf - sp.expand(pred)))
