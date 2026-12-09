# Pinned neighbours of a transverse vertex: a roll clearance, and its limit

Fresh review requested. Same fixed axial tetrahedron \(p_i\), transverse tetrahedron \(q_i\), radius \(R_0=\sqrt{3/8}\), cutoff \(5/32\). Both tetrahedra belong to the admissible compact \(X\). Fix \(k\). The *pin set* is \(P_k=\{x\in X: |x-q_k|=1\}\); every pin is high by the reviewed low-contact estimate (\(q_k\) ties all contact labels). If \(q_k\) owns all four contact colours, every branch at every pin must be dedicated.

For zero-deficit points use the nonnegative simplex coordinates \((\lambda,B)\) relative to the two tetrahedra, with \(|\lambda|^2+|B|^2=5/4\). The pair formula is \(|x-y|^2=5/4-\lambda\cdot\mu-B\cdot C\). A zero-deficit pin has \(B_k=0\), so its \(B\) is on the opposite triangle. These facts follow from the two tetrahedra's unit distances and the norm identity of [REVIEW_REQUEST.md](REVIEW_REQUEST.md).

## 1. Any triangle-supported pin has a majority transverse coordinate

Say a pin is triangle-supported if it belongs to a unit triangle entirely in \(P_k\). Its vertices \(x_1,x_2,x_3\) together with \(q_k\) form a unit tetrahedron, hence have centroid 0 and are all on the sphere (average squared norm about 0 is \(3/8\) plus squared centroid norm). The centred vectors \(v_j=x_j+q_k/3\) lie in \(q_k^\perp\), form an equilateral triangle of radius \(1/\sqrt3\), and span a plane \(U\). Write \(W=\Pi\cap q_k^\perp\).

For each axial contact, \(P_U p_i\) belongs to \((3/4)\operatorname{conv}\{v_1,v_2,v_3\}\): each inequality \(p_i\cdot v_j\ge-1/8\) follows from the unit outer bound, and these are the three side inequalities of that scaled triangle. Let \(L\) be the four rows of simplex coefficients for these projections. Its column sums are \(4/3\) since \(\sum_i p_i=0\). For any real \(t\) with three entries summing to zero,
\[
\|Lt\|^2\le(10/9)\|t\|^2. \tag{1}
\]
Indeed maximize the convex squared norm on the transportation polytope. At an extreme point of \(3L\) the positive support has no circuit (alternating perturbations), and leaf elimination makes all entries integers since the row/column totals are 3 and 4. Write the Jensen loss \((4/3)\|t\|^2-\|Lt\|^2=\sum_{a<b}(\sum_i L_{ia}L_{ib})(t_a-t_b)^2\). If a row is \((1,1,1)/3\), its loss alone is \(\|t\|^2/3\). Otherwise each row is pure or a permutation of \((2,1,0)/3\). Every column must meet a mixed row (total numerator 4 is not divisible by 3), so their weighted edges contain a spanning path, each weight at least \(2/9\). The sum of two path differences squared is \(\ge\|t\|^2\) on the zero-sum plane. This proves (1).

For \(w\in U\) take \(t_j=v_j\cdot w\). Tetrahedron/triangle tightness gives \(\sum_i(p_i\cdot w)^2=|P_V w|^2/2\) and \(\sum_j t_j^2=|w|^2/2\). By (1), \(|P_V w|^2\le(5/8)|w|^2\), hence \(|P_W w|^2\ge(3/8)|w|^2\). For \(w=v_j\) this says \((|B|^2-1/3)/2\ge1/8\), by the transverse face's Gram matrix. Thus \(\max B\ge |B|^2\ge7/12>1/2\). The triangle's three maxima are distinct, since the three \(B\)'s sum to 1 at every index other than \(k\). Any two such pins in the same aligned cone have squared distance at most \(5/4-(7/12)^2=131/144\), whether or not they belong to the same triangle. The subset is compact (projection from the closed set of unit triangles in \(P_k^3\)); this gives a compact three-colour cover of it with this explicit margin. In particular a pin graph all of whose vertices are triangle-supported cannot supply a four-colour obstruction by itself. This says nothing about clashes between these colours and pins outside that subset.

## 2. An arbitrarily small roll clears the whole zero-deficit pin set

Put site 0 at \(q_k/R_0\) and start with the other sites aligned with the other \(q_i\), then roll them around this axis. For every compact \(X\) as above, every sufficiently small **positive** roll has no unit edge in any dedicated cone on \(P_k^0=\{x\in P_k:|x|=R_0\}\). No point of \(P_k^0\) recycles, since its transverse score at \(q_k\) is \(-1/8<0\) and the largest site score is nonnegative.

Suppose there are rolls \(\phi\downarrow0\) and unit pairs \(x,y\in P_k^0\) sharing a rotated cone \(i\). Take limits \(x_0,y_0\) in one aligned cone \(i\). On the opposite simplex with three entries, shared-maximizer dot product is at least \(1/4\), with equality only for uniform vectors on different size-two supports meeting at \(i\) (prefix-mixture proof, or the simplex cells spanned by uniforms on subsets containing \(i\)). The unit identity forces equality and disjoint axial profiles. Therefore \(B_{x_0},B_{y_0}\) are edge midpoints on \(ij,i\ell\) respectively, \(\{i,j,\ell\}\) being the opposite face. Each axial profile has squared norm \(3/4\), and disjoint supports force two entries each, the fixed weights \((2\pm\sqrt2)/4\).

Write the three barycentric coordinates of \(x,y\), in order \((i,j,\ell)\), as \((1/2+a,1/2-a-c,c)\) and \((1/2+b,d,1/2-b-d)\), respectively; \(c,d\ge0\). Under a common positive roll one of the two midpoint seams shrinks at cone \(i\), the other expands (derivatives of the site-score differences at the midpoint are nonzero with signs of \(q_k\cdot(q_i\times q_j)\) and \(q_k\cdot(q_i\times q_\ell)\)). Swap names if needed so \(x\) is on the shrinking seam. Continuity of these derivatives in the point and angle yields \(2a+c\ge c_0\phi\) and \(2b+d\ge-C_0\phi\), with \(c_0>0\). Here the unrolled score differences are fixed positive multiples of the barycentric differences.

Define
\[
E_x=\lambda_x\cdot\lambda_{y_0}+(a+c)/2,\qquad E_y=\lambda_{x_0}\cdot\lambda_y+(b+d)/2.
\]
They are nonnegative by compatibility with the opposite limit point, and \(E_x\ge c_0\phi/4>0\). The shrinking inequality gives \(c\le4E_x\), \(|a|=O(E_x)\), and total axial mass of \(x\) outside its original support \(O(E_x)\) (the opposite limit profile is positive there). The expanding inequality gives the analogous bounds \(O(E_y+\phi)\) for \(y\). The *remaining two axial entries* also move by these orders: their sum changes by at most the outside mass, and their squared sum changes by at most a constant times the barycentric transverse change and outside mass squared, by \(|\lambda|^2=5/4-|B|^2\). Their limiting imbalance is nonzero, so recover the two entries from sum and squared sum locally with bounded derivative.

Expanding the unit identity for \(x,y\) about \(x_0,y_0\) now gives
\[
0<E_x+E_y=-(\lambda_x-\lambda_{x_0})\cdot(\lambda_y-\lambda_{y_0})-(B_x-B_{x_0})\cdot(B_y-B_{y_0})\le C E_x(E_y+\phi),
\]
a contradiction as \(E_y+\phi\to0\). This is a fixed compact input argument, not a universal angle. In particular, if all noncontacts other than \(q_k\) are zero-deficit pins, the default guard after a small roll gives a closed cover: dedicate the pins and use contacts for \(q_k\) and the axial tetrahedron. Compact parts attain their diameters and these are strictly below one. The pin conclusion alone does not assign nonpin points.

## 3. Positive deficits defeat all four aligned choices on open neighbourhoods

Use six lifts at deficit \(\delta=1/40\). Set \(S=1+4\delta\), \(t=\sqrt{61/242}\), \(g=2t-103/242\), \(a=(1+\sqrt{2g-1})/2\). For an ordered transverse pair \(ij\) use normalized shifted profile \(C_i=t,C_j=1-t\), zero elsewhere. For an ordered axial pair \(uv\) use \(A_u=a,A_v=1-a\), zero elsewhere. Actual simplex coordinates are \(\lambda=SA-\delta\mathbf1, B=SC-\delta\mathbf1\), giving the point \(\sum\lambda_i p_i+\sum B_i q_i\). The six ordered \((ij;uv)\) lifts are
\[
(01;01),\ (01;23),\ (02;01),\ (03;23),\ (12;21),\ (13;03).
\]
Here \(1/2<t<51/100\) gives \(3/5<a<3/4\). Norms follow from \(|A|^2=g\), \(|A|^2+|C|^2=261/242\), giving squared norm \(R_0^2-\delta\). All anchor distances are \(\le1\) by shifted nonnegativity; a lift is pinned to each omitted transverse vertex. Squared transverse heights are \(\ge121/800\) by \(|C|^2\ge1/2\).

For lift pairs the squared distance is \(5/4+2\delta+8\delta^2-S^2(A\cdot A'+C\cdot C')\), so admissibility is sum of dots \(\ge t^2\). Disjoint axial supports occur only among lifts with the same favoured transverse vertex: their C-dot is \(t^2\) on different edges and larger on the same edge. Opposite transverse edges have profiles with same large axial index, dot \(\ge a^2>t^2\). Otherwise both supports meet and the sum is at least \((1-a)^2+(1-t)^2>t^2\). For recyclers 0,1,2,3 use lift pairs numbered (5,6), (3,4), (1,4), (2,3) respectively (one-based). For each pair the unit hub \(q_k\) is omitted by both edges, the relevant axial contact choices are distinct, and the common dedicated cone is **strict** by \(t>1/2\). The hub forces both contact deletions, and the borrowers' unit edge prohibits sharing the dedicated label. Thus the one exact input fails on a neighbourhood of *each* aligned choice, with no requirement to thicken; only the hub's axial ties are used, as required by closed branches. For just one prescribed alignment its minimal core is the hub plus the two designated lifts (four branch copies).

The larger roll \((10,1,1,1)\) with recycled \(q_0\) escapes. The first four lifts recycle (their transverse profile strictly favours 0 and roll only decreases the best dedicated score), and the last two dedicate in separate incident cones (exact affine score comparisons at \(t=1/2,51/100\) suffice). Use default assignments. The unit hub and lift adjacencies above have different colours; contact-to-high shared labels are nonunit by the low estimate. This is a finite closed-cover witness, not a uniform claim on all inputs.

**Remaining lemma.** Handle positive-deficit pins beyond infinitesimal rolls (or find a joint all-frame obstruction), and control contact loans involving nonpins. Neither the good-frame formula for the original 14 points nor the zero-deficit pin theorem settles general compact inputs. Replay: same cap/env as in [REVIEW_REQUEST2.md](REVIEW_REQUEST2.md) with `Borsuk/agents/n6cov/pin.py`; `--mutate` reduces the transport bound from 10 to 9 and must reject. The small-roll theorem is a paper argument, not a sampled rotation test.
