# Flexible guard: compact equivalence for the full rule

Wave 4 · paper argument for fresh review; no Lean claim. Four-contact endpoint in ℝ⁶, with the notation of `REVIEW_REQUEST.md`. Put \(s=5/32\), \(R=\sqrt{3/8}\), \(T_*=\sqrt{997/1000}\). Wave-3 review: `review/R2_2026-12-09.md`, ALL NO GAPS.

## 1. Correct compact target

`REVIEW_REQUEST2.md` §3a is the dichotomy for **a single forced recycled-cone edge**, not the full flexible guard. §4 there supplies an exact example in which *every* frame is direct-edge-free but a particular frame has unsatisfiable clauses. This does not refute existential equivalence for all admissible inputs; it does prevent inferring it from §3a. The full-rule equivalence below uses **closed colour parts on all branches**, not just satisfaction of the exact unit clauses by an arbitrary, possibly nonclosed, assignment.

For fixed frame, a branch \(\tau\) is a contact maximizer \(i\) together with either low height \(h\le s\) or high height \(h\ge s\) and a closed cone \(D_j\). Include all matching branches at ties, including both height branches at \(h=s\). Write \(X_\tau\) for its closed domain in \(X\). Its list \(L_\tau\) is \(\{i\}\) for low or \(j=0\), and \(\{i,4+j\}\) for the other high branches. A **closed branch cover** consists of compact \(C_{\tau,l}\subseteq X_\tau\), for \(l\in L_\tau\), covering each \(X_\tau\), with \(C_l=\bigcup_\tau C_{\tau,l}\) containing no unit pair for every \(l\). Thus copies at ties may use different permissible colours; no overlapping colours are forced to agree. Each finite union \(C_l\) is compact and has diameter \(<1\) (empty parts permitted).

**Equivalence.** There is one \(0<T<1\) such that every finite admissible input has a flexible-guard frame and choices with monochromatic distances \(<T\) **iff** every compact admissible input has a frame with a closed branch cover. On the finite side the forward hypothesis may allow favourable tie-breaking; the reverse conclusion holds in the chosen frame for any tie-breaking.

**Compact covers → uniform finite bound.** Fix a compact \(X\), its good frame, and choose \(\eta>0\) with \(\max_l\operatorname{diam} C_l+3\eta<1\). Keep that frame. For every admissible \(Y\) sufficiently Hausdorff-close to \(X\), every point of every \(Y_\tau\) is within \(\eta\) of \(X_\tau\) (if \(X_\tau=\varnothing\), then \(Y_\tau=\varnothing\)). Otherwise along a counterexample sequence some fixed branch has violating points with a subsequential limit in \(X_\tau\) by closedness of its comparisons. Match each branch point to a nearby \(X_\tau\) point and use one colour covering the match in that branch. The bound rises by at most \(2\eta\), leaving strict slack. The admissible hyperspace is compact (§3a of the prior review); a finite subcover gives a common relaxed \(T<1\). This also transfers directly to bounded nonclosed sets by taking closures before the matching step or restricting a solution on the closure.

**Uniform finite bound → compact covers.** First choose \(\bar T\in(T_*,1)\). The reviewed same-nearest estimate at \(s\) and compactness of the outer body give \(s_+>s\) with every same-nearest pair of smaller height \(\le s_+\) at distance \(<\bar T\). Otherwise take a sequence with smaller height \(\downarrow s\), a fixed common maximizer and limits in the outer body. Fix \(s<h_0<s_+\), and choose \(T<\rho<1\) so close to 1 that \(\rho h_0>s\). For a compact \(X\), use

\[
Y=\{p_i\}\cup \big(\rho X+\overline B(0,\epsilon)\big),\qquad
0<\epsilon<\min\{(1-\rho)R,(1-\rho)(1-R),(1-\rho)/2\}.
\]

This is admissible by the contraction/thickening estimates in the prior §3a. Take finite nets of \(Y\) including the contacts, with mesh tending to zero. Use the assumed finite bound on each, and take subsequences so the frames converge to a frame \(Q\), the pattern of empty colour classes is fixed, and their nonempty compact colour classes converge to \(K_l\subseteq Y\) in Hausdorff distance. These limits cover \(Y\) and have diameter \(\le T\). If a point of \(Y\) has fixed strict contact and fan choices with height \(>s\) in \(Q\), then **every** \(K_l\) containing it uses one of that strict branch's two colours (one if \(j=0\)). Indeed any convergent sequence of same-colour net points eventually has that branch in the corresponding converging frames.

For \(x\in X\) with \(h\ge h_0\) and a closed branch \((i,j)\) in \(Q\), \(\rho x\) is high in \(Y\). Perturb it by arbitrarily small positive multiples of \(p_i\) in the axial component and of the \(j\)-th site in the transverse component. The perturbed points lie in \(Y\) and make both comparisons strict. Pass to a constant covering colour along a sequence of perturbations: some \(K_l\) contains \(\rho x\) with \(l\in L_{i,j}\). For this branch use the compact parts \(X_{i,j}\cap\{h\ge h_0\}\cap\rho^{-1}K_l\) for such allowed \(l\); their projections need no modification of \(Q\). For **every** branch at \(h\le h_0\), also put its whole lower portion in the corresponding contact colour. These additions respect the original lists, even for high branches. High-colour diameters cost at most \(T/\rho<1\); pairs involving any lower addition share a nearest label and cost \(<\bar T\). All parts are compact (both cuts at \(h_0\) closed) and cover each branch at every tie.

**Localized negative direction.** It suffices to construct **one** compact \(X\) with no closed branch cover in any frame. For every \(T<1\) its thickening \(Y\) above then contains a finite admissible witness on which *every* frame and tie-break fails at threshold \(T\): otherwise the net argument on this one \(Y\) constructs a cover of \(X\). This argument does not need a bound on the lengths of contradictory implication paths, or even a finite unit-distance UNSAT core on the original \(X\) in a prescribed frame. Whether such a compact \(X\) exists is open here.

## 2. A topological candidate and its exact limitation

A full radius-\(1/2\) circle lying in one closed branch is an obstruction in that frame. On the circle each point has its antipodal unit partner. Any two compact colour traces covering it and avoiding unit pairs would be disjoint (a point in both leaves no colour for its opposite); connectedness then forces one trace to be empty, impossible. A recycled branch has only one colour and also fails. But **no admissible input can supply such a circle in some branch of every frame**.

Let \(c+\tfrac12 S(U)\subset X\) lie in a single nearest-contact cell \(i\) and transverse cone \(D_j\). Here \(U\) is a linear subspace of positive dimension, \(S(U)\) its unit sphere, and the two chosen sites are unit vectors \(v=p_i/R\in V\), \(n=f_j\in\Pi\). The radius constraint on the whole sphere gives \(\|c\|^2+1/4+\|P_Uc\|\le3/8\). In each of the two tetrahedral spaces the three defining normals are \(a_k=f-f_k\), with \(f=v\) or \(n\) and the other sites in that space. Hemisphere containment gives \(a_k\cdot c\ge\|P_Ua_k\|/2\). Sum their squares using

\[
\sum_{k\ne j} a_k a_k^{\mathsf T}=\tfrac43 I+4 ff^{\mathsf T}
\]

on each space, a consequence of the tetrahedral Gram matrix. Together the lower and upper bounds for that sum give

\[
\tfrac{\dim U}{3}\le\tfrac13\dim U+\|P_U v\|^2+\|P_U n\|^2
 \le\tfrac43\|c\|^2+4[(v\cdot c)^2+(n\cdot c)^2]
 \le\tfrac{16}3\|c\|^2\le\tfrac23.
\]

Thus \(\dim U\le2\). For a circle all equalities hold, so \(c=\alpha v+\beta n\), \(\alpha,\beta\ge0\), \(\alpha^2+\beta^2=1/8\), and \(U\perp v,n\). Also each individual squared normal inequality is an equality. The three projected normals on \(v^\perp\cap V\) have length \(2\sqrt2/3\) with directions 120° apart, and likewise in \(n^\perp\cap\Pi\). Their equal quadratic evaluations imply the compression of \(P_U\) to those two planes is \(8\alpha^2 I\) and \(8\beta^2 I\), respectively: a symmetric form on a plane with equal values on three 120° unit directions is scalar. Consequently the axial projection of the circle is the circle of radius \(\sqrt2\alpha\) about \(\alpha v\) in the first plane (or one point if \(\alpha=0\)); its transverse projection is the circle of radius \(\sqrt2\beta\) about \(\beta n\) in the second plane (same degenerate convention). For example the projection map \(P_{v^\perp\cap V}|_U\) times its adjoint is \(8\alpha^2 I\), so when \(\alpha>0\) it is a multiple of an isometry between the two planes. All points of the original circle have squared norm \(3/8\).

For any other contact \(p_k\), the minimum of \(p_k\cdot x\) on the circle is \(-5R\alpha/3\): the axial site component is \(-1/3\) along \(v\) and the remaining length is \(2\sqrt2/3\). Since \(|x-p_k|\le1\) and both norms are \(R\), this is at least \(-1/8\). Thus \(\alpha\le3/(40R)\), \(\alpha^2\le3/200\), and \(\beta^2\ge11/100\). Every transverse projection on such a circle has height \(\sqrt3\beta>1/2\) and its normalized directions are exactly \(u\cdot n=1/\sqrt3\) on \(S^2\). In particular it is high. These parameters are possible: take \(\alpha=0\), \(\beta=\sqrt{1/8}\), and the circle in the transverse affine plane. It is admissible with the contacts and lies in the closed cone of site \(n\) (its latitude is the inscribed circular cap boundary), with all four contact maxima tied. This last containment also follows from the normal inequalities at equality.

Let \(N\) be the set of transverse site axes for which a circle of the classified kind is possible in \(X\). Two \(n,n'\in N\) must satisfy \(n\cdot n'>1/3\): otherwise choose a unit \(u\) with \(u\cdot n=1/\sqrt3\) and \(u\cdot n'=-1/\sqrt3\). If \(n'=-n\) this is immediate; otherwise take the component \(2(n-n')/(\sqrt3\,\|n-n'\|^2)\) of length \(\le1\) and complete to unit length perpendicular to both axes. Then the two circles include opposite transverse directions \(u,-u\), each of height \(>1/2\), violating diameter one even before using the axial components. If \(N\ne\varnothing\), choose \(n_0\in N\), take one fan site \(-n_0\) and the other three at dot \(1/3\) with \(n_0\). None lies in \(N\). If \(N=\varnothing\), all frames already avoid this mechanism. This excludes complete same-branch circles as an all-frame proof of failure, not other compact branch obstructions.

## 3. Exact unit satisfiability is too weak in a prescribed frame

There is a compact admissible curve strictly inside a prescribed **dedicated** cone, with only one nearest contact, whose exact unit clauses are satisfiable but which has no closed branch cover in that frame. Thus replacing the compact target by arbitrary unit-clause satisfiability would need an additional argument even in this geometry. This witness is **not** all-frame.

Let \(n\) be that cone's site and \(a_k=n-f_k\) the three normals. They have axial component \(4/3\) along \(n\), and perpendicular components of length \(A=2\sqrt2/3\) at 120°. Take unit \(t(\theta)\in n^\perp\) with azimuth measured from the first perpendicular normal. Set

\[
z(\theta)=-\cos(3\theta)/25,\qquad u(\theta)=\sqrt{1-z(\theta)^2}\,t(\theta)+z(\theta)n,
\qquad b(\theta)=n/3+u(\theta)/2.
\]

The curve is connected, lies on a radius-\(1/2\) sphere and has exact antipodes about \(n/3\) because \(u(\theta+\pi)=-u(\theta)\). These are its only unit pairs (possibly with multiple parameters for a point, which does not affect the antipodal map). Its transverse squared norms range from \(313/900\) to \(337/900<3/8\), so all points are high. It is strictly inside the chosen cone: for each normal it suffices to show \(|a_k\cdot u(\theta)|<8/9\). The shift by the normal's azimuth leaves \(\cos3\theta\) unchanged. By antipodal symmetry take \(p=\cos\theta\ge0\), and put \(q=4p^3-3p\). For \(p\le\sqrt3/2\), the absolute value is at most \(A\sqrt3/2+4/75=\sqrt{2/3}+4/75<8/9\). For \(p\ge\sqrt3/2\), it is the positive expression

\[
g(p)=A p\sqrt{1-q^2/625}-4q/75.
\]

Here \(0\le q\le1,\ 0\le q'\le9\), so its derivative is greater than \((9/10)(99/100)-9/(625\cdot99/100)-36/75>0\). The maximum is \(g(1)<8/9\), since \(A^2(624/625)=44928/50625<44944/50625=(8/9+4/75)^2\).

Give the whole curve the same axial coordinate \(w=(1/100)p_1/R\); this makes the unique nearest contact 1 everywhere. The norm bound \(337/900+1/10000<3/8\) and the contact bound \(337/900+(R+1/100)^2<1\) give admissibility with the contacts, without changing distances on the curve. In the prescribed frame it has the same two labels everywhere. Any arbitrary split of its antipodal pairs satisfies the exact unit clauses, but a closed two-colour cover is impossible by the disjointness/connectedness argument of §2. Equivalently for every \(T<1\) an odd number \(2m+1\) of equally spaced parameter values, with step \(m\), gives edges of length \(>T\) for all sufficiently large \(m\) by uniform continuity and \(u(\theta+\pi)=-u(\theta)\). The step graph is an odd cycle (\(\gcd(m,2m+1)=1\)), so this is a finite strict obstruction in that frame. The four contacts, at height zero, have distinct forced labels and have no unit edge to the curve.

There is a simple adaptive escape on this same input: put the recycled site at \(-n\). Every curve point has positive dot with \(n\), so never recycles, and the other three site scores compare only their planar terms at common axial component \(1/3\) along \(n\). Their closed traces lie in azimuth sectors of width 120°. Antipodes of the curve have azimuths separated by 180°, hence no unit edge in a dedicated trace. Use the dedicated label on each of those compact traces and the four contact labels on the contacts. This gives a closed branch cover.

## 4. Full adaptive escape when the noncontacts fit a radius-1/2 ball

**Claim.** There is one strict flexible-guard margin \(T<1\) over all admissible inputs whose noncontact points lie in a single ball of radius \(1/2\) (centre arbitrary, unrelated to the contacts). This includes an open enlargement of that subclass: the ball's radius can be increased to \(1/2+\xi\) for some common \(\xi>0\). The constants are qualitative. The full guard, including implication paths and ties, is covered here. Not every admissible set has the ball property.

For compact \(X\), write \(c\) for such a ball centre and \(m=P_\Pi c\). Every unit pair of noncontacts is antipodal about \(c\), hence has \(b+b'=2m\), and each noncontact has at most one noncontact unit partner (no unique-neighbour assertion for contact partners). If \(m=0\), two high antipodal transverse directions cannot lie in one pointed cone. Take any frame, use contacts for low or recycled branches and use dedicated labels on all other branches; low-contact edges are excluded by the reviewed estimate. The assigned branch parts are closed.

For \(m\ne0\), put the recycled site at \(-m/|m|\). The recycled cone excludes \(m\), so its high branches cannot contain both endpoints of any noncontact unit pair. Write \(n=m/|m|\). The three dedicated site scores have the same coefficient \(1/3\) along \(n\); comparing among them alone constrains each dedicated cone's planar projection onto \(n^\perp\) to a closed 120° sector. If a high unit pair belongs to one closed dedicated cone, its planar components are opposite, so both must be zero. Since the high endpoints are nonzero and negative multiples of \(m\) belong strictly to the recycled cone, both projections are positive multiples of \(m\). They cannot share a nearest contact: the distance identity and \(F\ge1/6\) rule out a unit pair with \(b\cdot b'\ge0\) and a common maximizer.

Let \(H\subset X\) consist of endpoints of high unit pairs in a common closed dedicated cone (heights \(\ge s\)), and \(P\subset X\) endpoints of all unit pairs sharing any nearest contact. Both sets are compact by closed comparisons and projection. They are disjoint: each \(x\in H\) has the unique noncontact unit partner just considered, not a shared-nearest partner, and no contact is a shared-nearest unit partner by the low estimate. Take a closed neighbourhood \(S\) of \(H\) in \(X\) disjoint from \(P\) (e.g. a small closed distance neighbourhood; take \(S=\varnothing\) if \(H=\varnothing\)). For each high dedicated branch use contact colour on \(X_\tau\cap S\) and the dedicated colour on \(X_\tau\setminus\operatorname{int}_X S\). Together they cover the compact branch. Every dedicated unit conflict would have endpoints in \(H\subset\operatorname{int}_X S\); every contact conflict involving \(S\) would hit \(P\). The remaining contact conflicts are excluded by the low estimate or the recycled-cone observation above. Thus these are closed branch covers, and the argument handles multiway ties without any choice of a preferred cone.

The relevant compact subclass of the admissible hyperspace is closed: for Hausdorff limits take a convergent subsequence of witnessing ball centres (if noncontacts exist, the centres have norm \(\le R+1/2\), and otherwise use 0). Every limiting noncontact can only be approached by noncontacts eventually, and passes its ball bound to the limit. By the forward compact-cover argument in §1, a finite subcover of this subclass gives a common threshold \(T\) and an open neighbourhood of the subclass in the full admissible hyperspace on which the threshold still works. The neighbourhood contains all inputs with a noncontact enclosing ball of radius \(1/2+\xi\) for some \(\xi>0\): a contrary sequence with radii tending down to \(1/2\) has a Hausdorff-convergent subsequence and bounded centres, limiting to the subclass inside the open neighbourhood. Compact/bounded scope follows as in §1. For example a transverse unit equilateral triangle at axial coordinate 0 is admissible with the contacts but does not fit the radius-1/2 noncontact ball. Conversely the displaced curve of §3 fits this ball but lies outside the small-saturation-defect theorem of wave 1 (its largest transverse self-orbit would have squared diameter at least \(4\cdot337/900\)).

## 5. Trying all four recycled choices of an arbitrary frame does not suffice

Here is a 10-point exact input in which **all four** closed cones of one frame have forced unit conflicts when recycled. Work in a transverse basis \(e_1,e_2,e_3\) with fan sites proportional to \((+++),(+--),(-+-),(--+)\). For type \(i\in\{1,2,3\}\), prescribe the zero-deficit barycentric vector uniform on \(\{1,i+1\}\). Each added point has transverse height \(1/2\), with direction as in the table.

| Point | Direction | Type |
|---|---|---|
| \(c_i\), \(i=1,2,3\) | \(e_i\) | \(i\) |
| \(a\) | \((-1/2,-1/2,-1/\sqrt2)\) | 3 |
| \(b\) | \((-1/\sqrt2,-1/2,-1/2)\) | 1 |
| \(d\) | \((-1/2,\sqrt{3/8},\sqrt{3/8})\) | 2 |

All added points lie on the prescribed sphere and satisfy contact constraints by nonnegative barycentric coordinates. Points of the same type have any transverse separation at most 1. For distinct types, the barycentric dot is \(1/4\), so admissibility requires directional dot \(\ge-1/2\), with equality giving an exact unit edge. The only coordinates of \(a,b,d\) below \(-1/2\) are their own type coordinates, so all cross pairs with the \(c_i\) are admissible. Among \(a,b,d\), \(a\cdot b>0\) in directional coordinates; their two potentially negative dots are \(1/4-(1/2+1/\sqrt2)\sqrt{3/8}\) and \(1/(2\sqrt2)-\sqrt{3/8}\), both strictly above \(-1/2\). For the first, square the positive quantities to reduce to \((3/8)(3/4+1/\sqrt2)<9/16\), equivalent to \(1/\sqrt2<3/4\); for the second use \(\sqrt{3/8}<5/8\) and \(1/(2\sqrt2)>1/8\).

The four cones in the listed order capture \((c_1,d),(c_1,a),(c_2,a),(c_3,b)\), respectively. Their directions have dot \(-1/2\), their types differ, and both nearest-maximizer sets contain 1. Cone inclusion follows from the three pair-sum tests, e.g. for \((+-- )\) they are \(x-y\ge0, x-z\ge0, -y-z\ge0\). Thus none of the recycled choices passes the **closed** test at unit distance in this orientation. By common contraction and thickening as in the reviewed §3a, for each \(T<1\) the four pairs can all be replaced by strict pairs of distance \(>T\) on one finite input for these four choices (take a copy of each endpoint per pair if choices differ). This does not impose any restriction beyond that orientation.

Adaptive escape on the original input: place the recycled site at \(-e_1\). Each \(c_i\) has dot \(\le0\) with this site so is outside the recycled cone. Give them their dedicated labels and give \(a,b,d\) their branch contact labels. Within the \(c_i\) and within \(a,b,d\) all distances are strictly subunit, and contact-colour pairings with the contacts are subunit by the low estimate. This is a closed branch cover in the new frame. In particular, trying all four sites of one arbitrary frame cannot by itself certify escape, but this example is not all-frame.

## 6. An absolute midpoint condition on single-edge blockers

Let \(M_X\subset\Pi\) be the transverse midpoints of the same-nearest unit pairs of \(X\) that fit some common closed fan cone, retaining even the tied nearest cases. A compact all-frame direct blocker must satisfy \(\operatorname{conv} M_X\supseteq \overline B(0,1/6+\kappa)\) for some **absolute** \(\kappa>0\), independent of \(X\). This complements the normalized high-endpoint obstruction in prior §2c; it is necessary, not sufficient, and says nothing about longer implication paths.

For a pair captured in one cone with site \(n\), write \(m=(b+c)/2\), \(d=(b-c)/2\). The cone comparisons give \(|a_k\cdot d|\le a_k\cdot m\) for its three normals, so the trace identity from §2 gives

\[
\tfrac43 (\|d\|^2-\|m\|^2)\le4[(n\cdot m)^2-(n\cdot d)^2].
\]

On a unit pair \(2(\|d\|^2-\|m\|^2)=F\ge1/6\); thus \(n\cdot m\ge1/6\) (the cone is on the positive side of its site). Equality would force \(F=1/6\) and \(n\cdot d=0\), hence both endpoint heights \(\le1/2\) by \(|b|\le3 n\cdot b\) on the cone. But equality \(F=1/6\) forces zero deficits by wave-1 (2), and forces the normalized barycentric vectors to be uniforms on size-two and size-three supports meeting only in the common maximizer: all nonzero terms of the prefix-mixture dot product must attain \(1/6\), which occurs only for sizes \(2,3\) in either order and intersection size one. One endpoint then has height \(1/\sqrt3>1/2\), contradiction. This proves strictness. The set of all such captured outer-body unit pairs together with their frames is compact (no ambiguity at ties); the continuous lower gap has a positive minimum \(\kappa\). The set is nonempty by the prescribed-cone example of wave 3. If every recycled cone is blocked, for each unit \(n\) there is such an \(m\in M_X\) with \(n\cdot m\ge1/6+\kappa\); support-function separation gives the asserted ball inclusion. In particular noncollinear, quantitatively spread chord midpoints, not just spread endpoints, are necessary.

## Replay

`bash .scratch/memcap.sh 290 20 python3 -O Borsuk/agents/n6row4/check3.py` checks the scalar slacks in §§2, 3, 5. `--mutate` changes the deformation's coefficient from 1/25 to 1/26 and must fail at `strict cone at p=1`. The compactness and geometry proofs are independent of that replay. Fresh review requested; no claim of unrestricted adaptive satisfiability.
