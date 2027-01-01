# Sharp simplex-cone chord gap in dimension four

Let \(P\) project onto \(\mathbf1^\perp\subset\mathbb R^5\), and \(C_i=\{x\in\mathbf1^\perp:x_i\ge x_k\ \forall k\}\). Fix \(j\ne i\). For \(x,y\in C_i\cap B(0,R)\) with \(|x-y|=1\), put \(A=x_i-x_j\), \(B=y_i-y_j\).

**Claim.** For \(1/\sqrt3\le R\le R_*=(10001/10000)/\sqrt3\), the exact minimum of \(A+B\) is
\[
 L(R)=3R\left(\frac{\sqrt{10/3}}4 k-\sqrt{\frac1{18}-\frac{k^2}8}\right),\qquad k=\frac1{2R^2}-1 .
\]
Thus \(L(1/\sqrt3)=(\sqrt{10}-\sqrt{14/3})/8\), and \(A+B\ge L(R_*)>6241/50000\) universally for \(R\le R_*\). For \(p\in[0,1]\), the exact minimum of \((1-p)A+pB\) is \(\min(p,1-p)L(R)\) on the same radius interval; the sharp uniform bound for \(R\le R_*\) uses \(L(R_*)\).

## Dot-product minimization

Write normalized endpoints as \(-Pu,-Pv\), where \(u_i=v_i=0,\ u,v\ge0,\ |Pu|,|Pv|\le1\); these coefficients are their winner gaps. A “free” coordinate is one not fixed in the minimization. Let \(T=\sum u_k,\ S=\sum v_k,\ h=Pu\cdot Pv\).

For a minimizing pair, KKT in each block (linear objective, convex constraints, strictly feasible small positive free entries) gives multipliers \(\lambda,\nu\ge0\) for the half squared norm constraints. On the free indices,
\[
 (Pv)_k+\lambda(Pu)_k\ge0,\quad (Pu)_k+\nu(Pv)_k\ge0,
\]
with equality when \(u_k>0\), resp. \(v_k>0\). Suppose both norms are one and \(\lambda,\nu<1\). If a free index is positive in both, its two centered entries are zero by the equalities. Varying that index by \(+1\) and \(-1\) in the two blocks is then tangent to both spheres with the zero/free-fixed entries held fixed. The sphere gradients on the positive free supports are nonzero: setting those entries to zero gives a point strictly inside the norm ball, and the directional norm derivative toward it is negative by convexity. Hence this tangent is realized by a smooth feasible sphere curve, with the positive entries staying positive. Its second-order Lagrangian form is \((4/5)(\lambda+\nu-2)<0\), impossible at a minimum. An index unused by both is also impossible when \(T,S>0\), by the first inequality. On each exclusive positive support, the entries are equal when its multiplier is positive, by the stationarity equality.

For completeness, with all four indices other than \(i\) free, \(h\) has a negative minimum (distinct rays suffice), and both norms are one by scaling. Summing the stationarity identities against \(u,v\) gives \(\lambda=\nu=-h\in(0,1)\); the cone is pointed, so \(h=-1\) is impossible. The supports therefore partition four indices. For \(p,q\) their sizes, unit norm and equal entries give \(h=-\sqrt{pq/((5-p)(5-q))}\ge-2/3\), using \(p+q=4\).

Now fix \(u_j=a,\ v_j=b\), with \(a+b\le 7/25\). For \(p=1,2\), let
\[
 T_p(z)=\frac{5z}{5-p}+c_p\sqrt{1-d_p z^2},\qquad
 c_p=\sqrt{\frac{5p}{5-p}},\quad d_p=\frac{4-p}{5-p}.
\]
This is the sum of coefficients for a normalized unit vector with gap \(z\) at \(j\), and \(p\) equal positive entries on the other three free indices: solve \(z^2+(T_p-z)^2/p-T_p^2/5=1\) with \(T_p>z\). Both functions increase on \([0,7/25]\), as checked below. A disjoint candidate of sizes 1 and 2 gives \(h\le ab-c_1c_2/5\le49/2500-1/\sqrt6<-3/8\) at the minimum. The first block stationarity equality, summed against the free \(u_k\), reads
\[
 \lambda\bigl(|Pu|^2-a(a-T/5)\bigr)=-h+a(b-S/5).
\]
Here \(S/5\in[0,1]\) (it is the winner coordinate of \(-Pv\)); the right side is \(>3/8-7/25>0\). Thus \(\lambda>0\), so the first norm is one. The cone floor gives \(\lambda\le(2/3+49/2500)/(1-(7/25)^2)<1\). The same holds for \(\nu\). The supports on the three free indices therefore partition them into sizes 1 and 2 (neither support can be empty since the radii are active). The minimum of \(h\) is the lesser of \(ab-T_1(a)T_2(b)/5\) and its swapped version.

## Optimize the total and attain equality

Put \(F(a,b)=T_1(a)T_2(b)/5-ab\). On \([0,7/25]\), \(T_1<3/2,\ T_2<7/3,\ |T_1''|<1,\ |T_2''|<4/3\): use the formula above and \(T_p''=-c_pd_p(1-d_p z^2)^{-3/2}\) (square at the right endpoint). Thus \(0<T_p'\le5/(5-p)\), by integrating the second derivative from zero. On \(a+b=z\), \(F\) is strictly convex, since its second derivative in \(a\) is
\[
 2+(T_1''T_2+T_1T_2''-2T_1'T_2')/5>2-(7/3+2+25/6)/5=3/10.
\]
Of the two endpoints, \(F(z,0)>F(0,z)\) for \(z>0\): multiply the difference by 5, and the linear coefficient is \((5/4)c_2-(5/3)c_1>2/5\) using \(c_2>91/50,\ c_1<28/25\). The difference of the radical terms is negative with magnitude \(c_1c_2 z^2/[12(\sqrt{1-d_1 z^2}+\sqrt{1-d_2 z^2})]<z^2/4\). The swapped objective has the same maximum.

Consequently, fixing physical total \(t=A+B\le7R/25\), the exact maximal squared distance is
\[
 D_R(t)^2=2R^2+2R^2F(t/R,0)
 =2r+\sqrt{5rt^2/6}+\sqrt{(2r/3)(r-3t^2/4)},\qquad r=R^2 .
\]
The bound uses norms at most \(R\); the minimizing-dot pair attains it with both norms \(R\). Explicitly choose a singleton \(\{k\}\) and its complementary doubleton among the three free indices. Take \(u_j=t/R,\ u_k=T_1(t/R)-t/R\), and \(v_j=0\) with \(v=T_2(0)/2\) on the doubleton; all unspecified entries are zero. Then \(x=-RPu,\ y=-RPv\).

The profile increases in \(t\) by the derivative of \(T_1\), and in \(r\) at fixed \(t\) by its radical expression. At \(R=R_*\), \(D_R(6241/50000)^2<1<D_R(62411/500000)^2\): rational upper bounds for the three terms at the first total are \((.66680001,.06579250,.26740703)\); lower bounds at the second are \((.66680000,.06579354,.26740686)\). These follow by squaring the last two entries with \(r=100020001/300000000\). At \(R=1/\sqrt3\), the displayed \(L(1/\sqrt3)\) is a root, by substitution, and is less than \(7/(25\sqrt3)\). Thus every intermediate \(R\) has its unit-chord root within the proved profile region. Solving \(k=(\sqrt{10/3}/4)(t/R)+(1/\sqrt6)\sqrt{1-3(t/R)^2/4}\) takes the smaller quadratic root (its vertex is outside \(0\le t/R\le7/25\)); this gives \(L(R)\). Larger totals outside that region cannot lower the gap. Smaller radii are handled by inclusion in either endpoint ball.

The matching pair has only one nonzero rival gap, and either endpoint order is allowed. Since \((1-p)A+pB\ge\min(p,1-p)(A+B)\), put the nonzero gap on the lighter endpoint to attain equality. This sharpness is for the cone and radius constraints alone, not for additional rotational-hull constraints.
