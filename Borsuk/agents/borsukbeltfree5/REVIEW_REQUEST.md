# Q10: a mixed-sign list obstruction and core-free cross-support slack

1. **Exact finite obstruction.** A legal protected coloring of 28 jointly compatible sites gives every unprotected edge a feasible pair of labels, including compatibility with *all* protected sites. The two mixed-sign edges cannot use a common assignment. Free reselection succeeds with the three required contact pins, even keeping the sharp core's colors.
2. **Core-free necessary condition.** In any compact strict failure, for every contact-adapted score frame some noncollar diameter edge admits two projection supports with mean cross slack \(\Gamma\ge(14+181E)/601>1/43+3E/10\), where \(E\ge0\) is defined below. In particular these supports cannot be all-cross-active or arbitrarily close to it. This is not sufficient for failure.

[Input audit](AUDIT.md) · [Exact verifier](check.py) · [Replay](EXACT.txt) · [Lean scalars and lists](Coupled.lean) · [Axioms](LEAN.txt).

## Hypotheses and the mixed-sign test

Use the endpoint normalization: the closed unit ball in \(\mathbb R^5\), all squared distances \(\le3\), three fixed unit equilateral contacts \(a_i\), whose labels are \(A_i\). Use \(W,V,e,u_r,m_r,z_r,g_{ri},S,P\) as in [Belt](../borsukbelt5/REVIEW_REQUEST.md#convex-support-and-the-joint-region); concretely \(g_{ri}=-a_i/2+m_r,\ m_r=\sqrt3 u_r/2,\ z_r=-u_r/\sqrt3+\sqrt{2/3}Ju_r,\ P=\operatorname{conv}S\). Keep \(A_i=\{a_i\}\), \(B_r=\{g_{ri}:0\le i<3\}\cup\{z_{r-1}\}\) on \(S\) for the diagnostic. This is not an extra Q10 pin. Use the same height \(h=x\cdot e\), deficit \(\alpha=1-\|x\|^2\), scaled projection \(p=(x-he)/(1+\alpha)\), halo \(\epsilon<1/100\) and a legal slab halfwidth \(\eta<1/100000\) (shrink the old parameter as necessary).

For a fixed legal coloring \(f\) of protected sites \(F\), let \(L(x)=\{0,\dots,5\}\setminus f(F\cap N_3(x))\); \(0,1,2\) are the \(A\)'s. The edgewise premise is \(L(x)\ne\varnothing\) for all remaining sites and \(\forall xy \in E_3\ \exists c\in L(x),d\in L(y):c\ne d\); the attempted conclusion is **one** choice of \(c_x\in L(x)\) for all remaining sites with \(c_x\ne c_y\) on every edge. Thus each menu already enforces compatibility with every protected site; taking a union of local witnesses is the invalid step.

### Realization

Let \(p_R=a_0/4+m_0,\ p_C=-a_0/2-m_0/2\). Both are grid midpoints in \(P\), of squared norms \(13/16,7/16\) and dot \(-1/2\). Set \(t=1069/1000,\ s=32/25,\ \lambda^2=48000000/48217813,\ \lambda>0\). Take \(x_0=\lambda t p_R,\ y_0=\lambda s p_C,\ v=(x_0-y_0)/\sqrt3\). Directly \(\|tp_R-sp_C\|^2=48217813/16000000\), so \(v\) is unit. Use unit \(k\in W\) perpendicular to \(a_0\) and \(\ell=Ju_0\) in \(V\). Then \(v,k,\ell,e\) are orthonormal. Write \(d=1/100000,\ L=\sqrt{3-5d^2}\). The unprotected sites are
\[
 X_\pm=y_0+Lv\pm dk+de,\qquad Y=y_0-de.
\]
Use these protected slab sites (\(2\le c\le23/10\)):
\[
 W_c=y_0+N_cv+cd\ell,\quad N_c^2=3-(1+c^2)d^2,\qquad
 U_{c,\kappa}=y_0+(L-M_{c,\kappa})v+\kappa dk+cd\ell,\quad
 M_{c,\kappa}^2=3-(q_\kappa+c^2)d^2,
\]
with positive roots, \(\kappa\in\{0,\pm1\}\) and \(q_0=2,\ q_{\pm1}=5\). For \(j=2,3,4,5\) use \(c_j=(18+j)/10\), freezing \(W_{c_j}\) and \(U_{c_j,0}\) at label \(j\). Freeze \(U_{2,-1}\) at 1 and \(U_{2,1}\) at 0. Keep \(S\) with its stated labels.

**Compatibility and region.** Before contraction, squared distances from \(tp_R,sp_C\) to \(S\) are at most \(1+t+\|tp_R\|^2=2.9974933125\) and \(1+s+\|sp_C\|^2=2.9968\), since both projection midpoints dot every anchor by at least \(-1/2\). Convexity, using \(0\), preserves the larger bound after contraction. All displayed sites lie within \(5d\) of their template (\(x_0\) for \(X_\pm,W_c\); \(y_0\) for \(Y,U_{c,\kappa}\)): the change in each axial offset is at most \(11d^2\), by the difference of square roots. The template squared norms lie between \(0.7\) and \(0.929\), and their \(V\)-norms exceed \(1/2\). Hence the inserted sites are nonunit, above the small ball and outside the contact collars; their squared distances to \(S\) are \(<2.999\). For \(X_\pm\) the unscaled projection dots \(z_0\) by at most \(-\lambda t/2+5d<-0.51\); for \(Y\) its projection dots \(a_0\) by \(-\lambda s/2<-0.51\). Thus each is beyond the halo. Their heights are \(\pm d\). For \(X_\pm\), \(\|X_\pm\|<0.97\) implies \(2d^2<\alpha^2\), and the largest scaled contact score is at most \(t/4+5d<1/3\). The ten other insertions have height zero.

**Edges.** With orthonormal coordinates, \(X_\pm Y\) and \(Y W_c\) are exact. Both \(X_\pm U_{c,0}\) are exact. For \(U_{2,\kappa}\), \(|\kappa|=1\), the edge to \(X_{-\kappa}\) is exact and the other square is \(3-4d^2\). For \(W_c,U_{c',\kappa}\), axial separation is \(N_c-L+M_{c',\kappa}\in(0,M_{c',\kappa}]\); the transverse square is \((\kappa^2+(c-c')^2)d^2\le2d^2\). Thus that pair is strict. Pairs in one template cluster have length \(<10d\). Within \(S\) the dots are \(\ge-1/2\) and same-class dots are \(\ge5/8\) in the \(B\)'s. This checks all pair types.

**Controls.** The menus are \(L(X_+)=\{0\}, L(X_-)=\{1\}, L(Y)=\{0,1\}\), so either sign alone extends, and each edge extends separately, but \(Y\) would need both 1 and 0. With noncontact labels free, put the entire \(x_0\)-cluster in \(B_0\), the \(y_0\)-cluster in \(B_1\) and keep the labels of \(S\). Every same-label square is then \(<2.999\). The exact replay checks 378 pairs, distinctness, 58 exact edges, all guards, the frozen menus and the repaired coloring. The same menus apply for every threshold sufficiently close to 3 from below, since the finite maximum nonedge square is \(<3\).

This falsifies edgewise sufficiency for **a legal protected assignment** in the sharp-core regions, with all six labels considered. It does not assert that the frozen slab labels arise from the parent's maximal-mass rule or that every protected assignment fails. There is no two-star restriction and no finite six-color obstruction.

## Core-free cross slack on a conflicting edge

For \(47/16\le U<3\) and compact \(K\), set \(N_U(x)=\{z\in K:\|x-z\|^2\ge U\}\); when nonempty let \(c_x\) be the nearest point to \(x\) in \(\operatorname{conv}N_U(x)\), \(n_x=x-c_x,\ s_x=\|n_x\|\). For \(r=\|x\|>0\), each neighbour has \((x/r)\cdot(x-z)\ge(r^2+U-1)/(2r)\ge U/2\), since \((1-r)(U-1-r)\ge0\). Hence \(s_x\ge U/2\). Projection gives \(n_x\cdot(z-c_x)\le0\), so \(\|z-c_x\|^2\le3-s_x^2\). In a convex representation of \(c_x\), all positive weights are on the supporting hyperplane at \(c_x\): the weighted average of \(n_x\cdot(z-c_x)\) is zero. Carathéodory there uses at most five sites.

**Scores and pins.** For any orthogonal transverse frame use the regular simplex of six unit score vectors \(b_i=(2a_i+e)/\sqrt5,\ b_{3+r}=(2u_r-e)/\sqrt5\), with pairwise dot \(-1/5\). Label \(A_i\) within distance \(1/20\) of \(a_i\); otherwise maximize \(b_j\cdot n_x\) (arbitrary if \(N_U(x)=\varnothing\)). These collars are disjoint. The \(b_i\) winning cone is generated by the five \(-b_j\) with \(j\ne i\): these form a basis, with \((b_i-b_k)\cdot(-b_j)=(6/5)[j=k]\). A winner has score at least \(\|n_x\|/5\) by the triangle inequality for its nonnegative coefficients. For a near pair \(x,y\) with \(x\) in collar \(i\) and \(y\) outside all collars, \(d(y,a_i)>33/20\), so
\[
 b_i\cdot(y-a_i)\le(1-d^2(y,a_i))/\sqrt5\le-3/4,\qquad
 b_i\cdot n_y\le-3/4+1/20+\sqrt{3-(47/32)^2}\le19/80< s_y/5.
\]
Same-collar distances are small and different collars have different labels. Hence a score conflict must be outside both collars.

**Cone diameter.** The minimum dot of two unit vectors in one winning cone is \(\ge-1/\sqrt2\). If its minimum is negative, it is not \(-1\) by the positive winning score. Varying a common positive coefficient in each unit vector separately shows the common generator is orthogonal to both vectors: if their dot is \(d_*\), stationarity of normalized variations gives \(g\cdot b-d_*g\cdot a=0=g\cdot a-d_*g\cdot b\). With coefficient totals \(A,B\), each of the \(k_*\) common coefficients is then \(A/6,B/6\) by the generator Gram form \((6I-\mathbf 1\mathbf 1^\top)/5\). Let \(m=6-k_*\) and let the disjoint remainders have sizes \(a,b\ge1\) (common coefficients alone cannot sum to the totals); \(a+b\le m-1\). The dot is \(-AB(1-k_*/6)/5\); the squared norms are at least \(A^2(1-k_*/6)(m/a-1)/5\) and its \(B,b\) analogue by Cauchy–Schwarz. Thus the negative normalized dot is at most \(\sqrt{ab/((m-a)(m-b))}\le1/\sqrt2\), since \(ab\le\lfloor(m-1)^2/4\rfloor\le m\le m(m-a-b)\). The last inequality uses \(3\le m\le6\). The bound includes ties.

**Exact limits.** If the compact input has no strict cover, for each \(U_j\uparrow3\) the score rule has a same-label near pair. The same holds for any sequence of compact \(K_j\) failing at \(U_j\). Fix a score frame and pass to a subsequence fixing the common label, with endpoints, supports and barycentric vectors converging (pad by repeats/zero weights). For varying inputs use the Hausdorff limit \(K\) of that subsequence. The limiting pair \(x,y\) has square 3; both are at distance \(\ge1/20\) from the contacts. The limiting supports are exact neighbours in \(K\), with \(c_x,c_y\) their weighted means. They are on their respective supporting hyperplanes and have squared radii \(R_x^2=3-s_x^2,\ R_y^2=3-s_y^2\) about the means. Averaging squares shows these are minimal ball radii. The partner displacement squares satisfy \(\|c_x-y\|^2\le R_x^2,\ \|c_y-x\|^2\le R_y^2\), by the projection estimate before the limit. The limit need not preserve all exact neighbours of \(K\); only the selected tuple averages and inequalities are used.

**Coupling.** Take independent draws \(u,v\) from the limiting supports of \(x,y\). Let \(T=R_x^2+R_y^2,\ B=\|c_x-y\|^2+\|c_y-x\|^2\le T,\ \Gamma=\mathbb E[3-\|u-v\|^2]\), and set
\[
 E=4\mathbb E\sum_{w\in (x,y,u,v)}(1-\|w\|^2)+\|x+y+c_x+c_y\|^2\ \ge0 .
\]
Expand the four-point distance-sum identity (with multiplicity). The mean sum of its six squares is \(12-\Gamma+T+B\), and is also \(16-E-T\). Hence \(2T+B=4-E+\Gamma\). With \(z=y-x\), the exact distances give
\[
 z\cdot(c_x-y)=-(R_x^2+\|c_x-y\|^2)/2,\quad
 z\cdot(c_y-x)=(R_y^2+\|c_y-x\|^2)/2,\quad
 2(c_x-y)\cdot(c_y-x)=\Gamma .
\]
Thus \(n_x\cdot n_y=-3+(T+B+\Gamma)/2\). Common winning cone and \(s_xs_y\le3-T/2\) give
\[
 3\ \le\ (T+B+\Gamma)/2+(99/140)(3-T/2).
\]
Here \(99/140\ge1/\sqrt2\). Multiplying by 420 after clearing the factor 2 gives \(738\le123T+420B+420\Gamma\le181(2T+B)+420\Gamma\), hence \(601\Gamma\ge14+181E\). One cross pair has square at most \(3-(14+181E)/601\). Even dropping the centroid and support deficits gives \(\Gamma>1/43+(6/5)(2-\|x\|^2-\|y\|^2)\). This removes all-cross activity and a quantitative neighbourhood for limiting score conflicts at any support sizes, without the sharp core.

**Controls.** Add a transverse unit equilateral triangle \(x=-e,\ y=(\sqrt3/2)u_0+e/2,\ w=-x-y\) to the pinned triangle. The two exact neighbourhoods have means \(-x/2,-y/2\) and give \(\Gamma=3/4,E=1/4\). \(B_0\) can win at both \(x,y\) (one tie), but free recoloring succeeds. In contrast take \(x,u=(e\pm u_0)/\sqrt2,\ y,v=(-e\pm\ell)/\sqrt2\) with the pinned triangle. The cross-active four-cycle has \(\Gamma=0,E=1\), \(n_x\cdot n_y=-2,\ s_xs_y=5/2\); the cone premise is false. These are geometric positive and negative controls, not true strict failures.

## Strict transfer and remaining quantifiers

With common contacts pinned, nearest-point transfer between compact inputs at Hausdorff distance \(\delta\) costs at most \(2\delta\) in length. The infimal six-label length is therefore \(2\)-Lipschitz. The family of compact nonempty subsets of the unit ball containing the contacts with all squares \(\le3\) is Hausdorff compact (closed conditions on the compact hyperspace). Strict covers of **all** compact inputs would imply **one** \(U<3\) by taking the maximum infimal length and choosing a slightly larger length still below \(\sqrt3\). Conversely failures approaching 3 have a strict failure in the limit. Closure handles nonclosed inputs. Exact-edge avoidance on an infinite set without a strict length bound does not suffice.

Open: \(\exists U<3\,\forall K\,\exists f\) with only the contact pins; even with \(S\subset K\), simultaneous legal protected labels and extension for both signs are not universal here. The exact negative retires the stated implication with a fixed legal boundary coloring, not all adaptive boundary choices; the cross-slack condition constrains, but does not exclude, a core-free strict failure. The Lean declarations check scalar estimates and finite menu/lift controls, not convex projection, the score/cone geometry, the full finite construction, or compact Q10.
