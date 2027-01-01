# Exact weak face gap at ξ = 1/100000

Claim for review: in the sum-zero hyperplane of ℝ⁵, if unit-distance \(x,y\) lie in the same winner cell \(C_i\) and \(|x|,|y|\le D/\sqrt3\), \(D=100001/100000\), then for every \(j\ne i\), \(A+B>17/250\), where \(A=x_i-x_j\) and \(B=y_i-y_j\). This uses the inherited radius bound, not the sharp profile.

Let \(P\) project off the all-ones vector. Every vector in \(C_i\cap C_j\) is \(-P U\) with \(U_i=U_j=0\) and \(U\ge0\). The minimum dot product between unit vectors \(-P U,-P V\) in this face is negative (take distinct singleton supports); write it \(-\lambda\). Compactness gives attainment; \(\lambda<1\) since opposites would make \(U+V\) constant and its two forced zeros would then make it zero. At a minimizer, variation in a free \(U_k\) has normalized derivative \((V_k-\bar V)+\lambda(U_k-\bar U)\ge0\), with equality when \(U_k>0\). The reverse derivative does the same for \(V_k\). Thus every free index is used (both zero would give a negative derivative); on shared support both centred coordinates are zero. With \(p,s\) exclusive indices of \(U,V\), summing the centred coordinates gives \(p\bar V=\lambda(s+2)\bar U\) and \(s\bar U=\lambda(p+2)\bar V\). Hence \(p,s\ge1,\ p+s\le3\), and \(\lambda^2=ps/((p+2)(s+2))\le1/6\).

Set \(u=|x|,v=|y|,c=\sqrt{3/10},L=1/\sqrt6\). The average of coordinates \(i,j\) has functional norm \(c\) on the sum-zero hyperplane. Hence \(x_j\le cu-A/2\) and \(y_j\le cv-B/2\). Put \(X=x+A P e_j,Y=y+B P e_j\) in the joint face. Then \(|X|^2\le u^2+2cuA-A^2/5\le(u+cA)^2\), and likewise for \(Y\). Expanding \(X\cdot Y\) and using the upper bounds on \(x_j,y_j\) gives
\[
x\cdot y\ge -Luv-(1+L)c(vA+uB)+(1/5-Lc^2)AB.
\]
The last coefficient is positive since \(L<2/3\). With \(R_*=D/\sqrt3\), it follows that \(1\le 2(1+L)R_*^2+2(1+L)cR_*(A+B)\). Rearrange:
\[
A+B\ge\frac{\sqrt{10}}{D}\left(\frac{6-\sqrt6}{10}-\frac{D^2}{3}\right)
>\frac{79}{25D}\left(\frac{71}{200}-\frac{D^2}{3}\right)
=\frac{51334199921}{750007500000}>\frac{17}{250}.
\]
The rational parentheses are positive, \(79^2<10\cdot25^2\), \(49^2>6\cdot20^2\), and the last fraction difference has numerator \(333689921\) on denominator \(750007500000\). This is a standalone derivation of the weak gap, pending fresh review; it does not review the ring/axis transfer.
