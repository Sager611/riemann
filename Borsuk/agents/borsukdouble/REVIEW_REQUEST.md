# Open3: independent exterior wall and orbit-compatible joint cutoff

Submitted for review. Independent row-wide exterior wall; one uniform joint cutoff for data with compatible transverse 120° orbit completion of the active kernel, including arbitrary multiplicity. General data remain open.

## 1. Exterior wall

Let \(r\in[1521/5000,1/3]\), \(R=\sqrt r\), \(x=(u,b)\in W\oplus\Pi\), and \(p_i=Rq_i\) be the three contacts, with \(0\) in their convex hull and pair distances at most one. Sites lie in the radius-\(R\) ball and the three contact unit balls. Closed owner cells maximize \(u\cdot p_i\).

**If \(x,y\) share a closed owner and \(\|b_y\|\le1/4\), then \(\|x-y\|^2<199/200<.999^2\).** Other pairwise compatibility is not needed.

Write \(c=(2r)^{-1}-1\in[1/2,2/3]\), \(M=\arccos(-c)\). No contact gap is \(\ge\pi\): a closed containing semicircle and centre containment would force an antipodal pair, impossible since \(2R>1\). Chord bounds place all gaps in \([2\pi-2M,M]\). Divide a Voronoi cone into its two halves along \(q_i\). Write \(u_x=R(a_xq_i+e_xv_x)\) with nonnegative coefficients and outer bisector \(v_x\); either half works at the central seam or at zero. Then \(R^2e_x^2+\|b_x\|^2\le\|x\|^2\). Opposite bisectors are separated by at most \(M\), and each makes an acute angle with \(q_i\). Hence \(u_x\cdot u_y\ge-cR^2e_xe_y\) in opposite halves; in the same half the dot is nonnegative.

For the contact \(q_j\) opposite \(v_y\), \(-q_i\cdot q_j\ge1-2c^2\). The deviation of \(-q_j\) from the bisector is at most \((3M-2\pi)/2\) (half the absolute difference of the other gaps). Its cosine is nonnegative with square at least \((1+\cos(3M))/2=(1+3c-4c^3)/2\ge49/54>(19/20)^2\). With \(k=19/20,\ t=\|y\|^2\), the unit contact ball therefore gives
\[
k e_y+(1-2c^2)a_y\le -q_j\cdot u_y/R\le (1-t)/(2r)-1/2 .
\]

For a box \(r\in[l,h],\ t\in[t_l,t_h]\), put \(C=1/(2l)-1,\ m=1-2C^2,\ d=(1-t_l)/(2l)-1/2\); take a rational \(U\le\sqrt{\max(0,(t_l-1/16)/h)}\). Then \(a_y+e_y\ge\|u_y\|/R\ge U\) and \(0\le e_y\le1\). With \(0\le m<k\), we get \(e_y\le E=\min(1,d/k,(d-mU)/(k-m))\). Cauchy–Schwarz on \(Re_x,\|b_x\|\) gives
\[
\|x-y\|^2\le r+t+2\sqrt r\sqrt{c^2 r e_y^2+\|b_y\|^2}
       \le h+t_h+2\sqrt{h(C^2hE^2+1/16)} .
\]
[exterior.py](exterior.py) splits the radius interval into 8 equal closed pieces and \(t\in[0,1/3]\) into 48, trimming at \(t\le h\). It floors \(U\) by integer square root and checks \(E\ge0,\ g=199/200-h-t_h>0,\ 4h(C^2hE^2+1/16)<g^2\) on all 372 nonempty boxes. [Wall.lean](Wall.lean) checks the scalar inequalities and separately computes the box tests. This replaces the old interval-trigonometric U1P dependency for the own-colour wall, not its thickened-cell extension.

## 2. Residual-list and seam applicability

- Freeze \(\|b\|\le1/4\) to any eligible owner. Closed patch marks include the limiting boundary at \(1/4\). Own colour \(i\) survives **all** frozen exterior sites of colour \(i\) at every \(T\ge.999\); both reserves survive simultaneously because neither is frozen there. The wall also covers all exterior–exterior pairs in one colour, including ties. Foreign colours need their own tests.
- In the [trimmed rule](../borsukreserve/REVIEW_REQUEST.md), activate a copy with a same-mark witness at distance \(\ge T\); inactive copies can take own. A joint reserve conflict retains both endpoints, **both** activation witnesses and the actual cross-mark distance. Unlike the [full-patch reserve rule](../borsukloans/REVIEW_REQUEST.md), the argument need not colour inactive sites by the fan. Restrict a single proper active colouring to the [near-extreme sets](../borsukphase/round2/REVIEW_REQUEST.md), whose witness condition uses \(\cos\phi\ge-c-\zeta,\ \zeta\ge0\). Remaining active lists are \(\{i,3,4\}\) less colours of precoloured neighbours, with all residual edges tested. No arbitrary prescribed precolouring, thickened-colour availability or loan test is inherited.
- At the skew zero seam the free tuple applies only to the exact fixed fans, lists and incidences in the [repair](../borsuklong/REVIEW_REQUEST.md#1-supersede-only-the-skew-pinning-implication). A closed seam need not force its zero-sector label. The strict joint rotation is a control, not a refutation across phases. The criterion below makes all selected closed traces safe.

## 3. Intrinsic angular gap charge

Use the compact marked row at the unit threshold, \(L=2\pi/3\). A short edge has bearing separation \(\phi\le L\). The [long filter](../borsuklong/REVIEW_REQUEST.md#3-exact-geometric-filter-and-falsifier) leaves off-rim/off-rim and complementary rim/off-rim edges between active copies; rim/rim and same-mark short starts are null by its quadratic depth argument. To see applicability, set \(a=\|u\|,B=\|b\|,s=a^2+B^2\) and prime the second site's quantities. The unit deficit is
\[
(1+c)(2r-s-s')+c((a-a')^2+(B-B')^2)
 +2(u\cdot u'+caa')+2BB'(\cos\phi+c).
\]
When the horizontal angle is \(\le M\), every term is nonnegative for a short edge. Equality forces the equilateral endpoint, equal radial profiles and \(\phi=L\). Positive horizontal lengths must span the full owner cone if in one owner; a rim site and a non-rim site cannot do so in an incident mark. Between rim rays the angle is always \(\le M\). For an ordered rim-ray pair at the endpoint, cross two starts separated by \(\psi\le\pi/6\) from the earlier start to the later end. The horizontal defect is zero (or both are polar), both norms are full, and \(\cos(L+\psi)-\cos L\le-\psi/2\). Compatibility and \(BB'\ge1/16\) imply \(\psi\le56(a-a')^2\) using \(|B-B'|\le(12/5)|a-a'|\). Depth bins of width \(O(1/m)\) therefore cover starts by \(O(m)\) intervals of length \(O(m^{-2})\) in each of finitely many angular and ordered-ray groups. This justifies the null exclusion for arbitrary multiplicity. The new charge only uses actual compatibility and is valid even before filtering.

For any fixed intrinsic fibre \((u,B)\), let \(S\) be the compact set of bearings of available sites at that horizontal projection and transverse length, including inactive sites. If an endpoint in \(S\) has a unit short edge to \(y\), every bearing in \(S\) lies at angular distance \(\le\phi\) from \(y\): with the profile fixed, chord distance increases strictly with bearing separation. Thus the antipode of \(y\)'s bearing lies in a complementary gap of \(S\) of length \(g\ge L\), and the unit endpoint is a nearest gap end.

Lift the gap to \((a,a+g)\), with antipode \(t\). At the left end \(t\le a+g/2\); the shorter arc runs from \(t-\pi\) to \(a\). Its possible closed-sector starts lie in \([a-L,a+g/2-\pi]\). At the right end \(t\ge a+g/2\); the shorter arc runs from \(a+g\) to \(t+\pi\), and starts lie in \([a+g/2+\pi-L,a+g]\). Both envelopes have length \((g-L)/2\), including the degenerate \(g=L\) case. Take their images modulo \(3L\). A singleton fibre has one gap of length \(3L\) with physically coincident ends; its short edges occupy at most the singleton's one sector away from seam phases.

**Joint criterion.** Choose finitely or countably many intrinsic fibres hitting the filtered edges, allowing a leftover set \(U_0\) of bad starts. Charge each fibre
\[
\Gamma(S)=\sum_{g>L}(g-L).
\]
If \(|U_0|^*+\sum_S\Gamma(S)<2L\), an open cover of the starts of length \(<2L\) gives mean translated occupancy \(<2\). A positive-length set of phases has at most one bad sector. Avoid the rim-null starts. Use the bad slot as own for all marks and the other two slots as 3 and 4 **in the same choice**. Same-mark unit edges are absent within each sector; across marks the own labels differ. Each reserve passes on its entire union.

One nonsingleton fibre hitting all retained edges suffices: one gap has \(g<3L\); two or more large gaps have sum of excesses \(\le L\). A singleton pivot can be free if all other edges have bad-start measure \(<L\): project their starts modulo \(L\) and choose a phase missing the projection. No bound on the number of active endpoints or activation witnesses is imposed.

**Per-gap sharpness.** [gap_control.py](gap_control.py) checks a compatible nine-site set at the equilateral endpoint, in coordinates multiplied by \(\sqrt3\). Four rim sites at \(u=(-1/2,0)\) have transverse vectors \((\pm1/6,\pm\sqrt{26}/6)\) and antipodal same-mark unit witnesses. The complementary site \((4/5,0,3/5,0)\) has a same-owner unit witness \(((3\sqrt3-4)/10,0,-(4\sqrt3+3)/10,0)\). The two rim sites with third coordinate \(-1/6\) join it at unit distance with \(\cos\phi=-1/(3\sqrt3)>-1/2\); they bound the gap of length \(2\pi-2\phi\) centred at its antipode. Both envelopes for this gap are attained. Contact 2 is a real exterior deletion at the rim sites. A simultaneous five-colouring is checked without a fan; removing the complementary activation witness fails the control.

## 4. Orbit-compatible filtered kernel: arbitrary multiplicity

**Theorem.** There are \(T\in[.999,1)\) and \(\eta,\epsilon>0\) which work uniformly in the row. Track the endpoints of every actual cross-mark pair of \(T\)-active copies at distance \(\ge T\), bearing angle \(\le L\), with at least one horizontal projection at distance \(\ge\eta\) from the union of rim rays. If the transverse \(120^\circ\) orbit completion of this tracked union has diameter \(\le1+\epsilon\), the datum admits a joint five-cover at \(T\), including its frozen exterior. The rest of the active kernel need not be orbit-compatible. This includes invariant patch unions, without any mark invariance, countability, near-extreme or paired-carrier assumption.

First treat a compact **invariant** patch union with diameter \(\le1\) in the contact ball/lens, without assuming exterior compatibility for added orbit sites.

For profiles \(P=(u,B)\), \(Q=(v,D)\), put \(F(P,Q)=\|u-v\|^2+B^2+D^2+BD\). Two transverse bearing residues modulo \(L\) with circle distance \(\psi\le L/2\) have maximal angular separation \(L+\psi\) over the rotations of the second site. Compatibility therefore gives
\[
F(P,Q)+2BD(\cos L-\cos(L+\psi))\le1.
\]
In particular all \(F\le1\), strict short unit edges are impossible, and every short unit edge has \(F=1\) and a shared bearing residue modulo \(L\).

For two such ordered edges \(P_iQ_i\), let \(\psi\) be the residue distance between the edges, \(w_i=u_i-v_i,\ S_i=B_i+D_i,\ Z_i=B_i-D_i,\ X=\|w_1-w_2\|\); write \(\Delta\) for differences. The concave cosine loss on \([0,L/2]\) is at least \(\psi/4\) by its endpoint secant, and \(B_i,D_i\ge1/4\). Thus **both crossed orbit pairs** have \(F\le1-\psi/32\). Subtract the crossed sum from the two equalities; the result is
\[
\psi/16\le-2\Delta u\cdot\Delta v+\Delta B\,\Delta D
 \le X^2/2+((\Delta S)^2-(\Delta Z)^2)/4.
\]
The edge equalities are \(\|w_i\|^2+3S_i^2/4+Z_i^2/4=1\). Since \(S_i\ge1/2,\ |Z_i|\le S_i,\ \|w_i\|\le1\), subtracting them yields \(|\Delta S|\le (8/3)X+|\Delta Z|/3\). Squaring with \((a+b)^2\le2a^2+2b^2\) in the previous display gives \(\psi\le65X^2\). In particular the residue is a well-defined quadratic-Hölder function of \(w\) on its compact domain in the **two-dimensional** plane \(W\).

**Critical-dimension nullity.** If \(f:E\subset\mathbb R^2\to\mathbb R/L\mathbb Z\) obeys \(d(f(x),f(y))\le C\|x-y\|^2\) on bounded compact \(E\), its image has zero length. The non-density points of \(E\) are planar null, and ball covers of arbitrarily small total squared radius give null image. For each density point \(x\) and any \(\varepsilon>0\), at all sufficiently small \(r\) every point of \(B(x,5r)\) is within \(\varepsilon r\) of \(E\) (a missing ball would contradict density in \(B(x,6r)\)). Approximate a segment from \(x\) to a point of \(E\cap B(x,5r)\) by \(O(1/\varepsilon)\) sites of \(E\) with steps \(O(\varepsilon r)\). Its image stays within \(O(C\varepsilon r^2)\) of \(f(x)\). A disjoint-ball \(5r\) cover of the density points has bounded total \(r^2\); the image therefore has outer length \(O(C\varepsilon)\). Let \(\varepsilon\downarrow0\).

All short starts are thus null in the quotient, even if uncountably many distinct intrinsic fibres contribute degenerate \(g=L\) gaps. Any phase outside that null set makes **both** reserves and every own slot safe. For uniformity, suppose the theorem fails for \(T_n\uparrow1\) and \(\eta_n,\epsilon_n\downarrow0\). Extract contacts, closed marks and tracked endpoint traces in Hausdorff distance, treating empty traces separately. Tracked endpoint traces are compact projections of closed pair constraints on the compact active marks; witnesses live in the original marks. The rim rays vary continuously after choosing cyclic contact order on a subsequence. Completing the tracked limit by its orbits preserves contact and owner tests and has diameter \(\le1\). Choose one phase avoiding its short starts and the rim/same-mark null starts of the full limiting datum. A failure of this same simultaneous fan at \(T_n\) gives a limiting bad pair **with both activation witnesses**. Pass to a subsequence: if tracked, both endpoints lie in the completed limit; if same-mark, the limiting short edge is a null-start one; otherwise both projections were within \(\eta_n\) of rim rays, so the limit is rim/rim. No case can fail in the chosen closed fan. Inactive sites and exterior join by §2. Rotated sites are not used to test exterior loans or to enlarge the final domain.

The same theorem allows any fixed finite number of compact packs, with each tracked pair captured **together** in at least one pack and each pack's orbit diameter bounded separately. Extract the pack limits and avoid the union of their null sets in **one** phase. No cross-compatibility of the added orbits is assumed. For exact data, even countably many orbit-compatible packs give a null union; uniformity here uses a fixed finite number.

This includes a neighbourhood of the invariant data: \(d_H(P,\operatorname{Rot}_L P)\le\delta\) bounds the patch orbit diameter by \(1+2\delta\), even if \(P\) itself is not invariant. Neither uniform constant is claimed explicit. Blanket symmetrization is false: the exact gap control gives a forbidden orbit pair for any transverse start (see replay).

## 5. Uniformity and unsolved scope

For a family whose compact closure satisfies the joint condition at every limit (or otherwise has a good closed fan), fix a good fan and own slot at each limit. If cutoff failures tend to 1, extract the failing pair **and both activation witnesses**; marks, closed sectors and distances persist, contradicting exact safety. A finite subcover gives one \(T<1\); increase to at least .999 and add the inactive sites and exterior by §2. For arbitrary bounded sets use the compact closure, or the finite-margin bridge. Exact finite pointwise colouring alone is insufficient.

The non-fan alternative needs a simultaneous **closed** cover of active traces using actual available lists. Unit edges must be absent jointly in all five traces, not only in two separate completions. Strict separation from conflicting pairs and from the compact exterior trace of any borrowed colour permits neighbourhood enlargement and finite-subcover uniformization. This does not justify any arbitrary nonclosed pointwise assignment at 1.

**Open:** exclude an exact compact datum with at least two bad sectors at every phase outside the null starts, or prove general closed-list completion. The exterior dependency and the orbit-compatible active class are discharged conditionally on review; controlling the joint union when the active orbit completion is incompatible is not. No dimensional settlement. [Replay](CHECKS.md).
