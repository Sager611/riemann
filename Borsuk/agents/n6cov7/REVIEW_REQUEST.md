# ℝ⁶ row 4: polar-axis barrier, branch saturation, and generic triangle clearance

Fresh review requested. Fix the four regular tetrahedral contacts, squared radius \(R^2=3/8\), and guard \(s=5/32\). Use all closed branches as in [the reviewed definition](../n6row4/REVIEW_REQUEST3.md#1-correct-compact-target). Admissible \(X\) is compact, contains the contacts, lies in the radius-\(R\) ball, and has diameter 1. Write \(x=(w_x,b_x)\) in the axial and transverse 3-planes. No unrestricted endpoint or Lean claim.

## 1. Two failed polar axes on one exact diamond

The proposed universal shortcut was to put the recycled site opposite the transverse direction of **some maximizer of transverse height on the active core**, then choose the roll and use full lists. An admissible unit diamond retaining the six-site chain defeats this for both maximizers, all rolls and all closed copies. A different axis repairs the same input.

Set \(H=(+++,+--,-+-,--+)\) with entries ±1 in both coordinate charts and contacts \(H_i/(2\sqrt2)\). Retain the circle-free rational chain [here](../n6cov6/MINIMAL_FAILURES.md#five-edge-contradiction-using-three-distinct-contact-labels), not the inherited circle or lenses. Put
\[
 c=(.03H_0,.201H_0),\quad u=7(874,-714,-160)/(40\cdot403),\quad d=(u/7,u),\quad A=c+d,\quad B=c-d.
\]
For \(v\) equal to \((-18,9,9)/500\) or \((9,-18,9)/500\), take \(p=(0,-H_0/2)\) and
\[
 t=(H_0/10-7v,(1/2-\lfloor10^{12}\sqrt{519}\rfloor/(50\cdot10^{12}))H_0+v),\qquad h_v=c+p-2(p\cdot t)t/|t|^2.
\]
Call the two lenders \(L,M\), respectively. Everything added is rational. The reflection preserves \(|h_v-c|^2=3/4\); both \(t,p\) are orthogonal to \(d\), and \(|d|^2=1/4\). Thus \(AB,AL,AM,BL,BM\) are unit. `diamond.py` checks all remaining pairs, norms, heights, and sole nearest contact 0 of the extras. For a contact distance use \(|x|^2+3/8-H_i\cdot w_x/\sqrt2\), tested at both rational endpoints of a certified root enclosure. All extra–chain and extra–contact distances are strictly subunit; \(LM\) is subunit. Only \(A,B\) maximize height, also on the active core since both are in it.

If the recycled site is \(n=-b_A/|b_A|\), every dedicated site has longitudinal component \(-1/3\) along \(n\) and transverse norm \(2\sqrt2/3\). A projection \(b\) with \(n\cdot b>|b|/\sqrt3\) wins the recycled site strictly in every roll: its longitudinal score beats \(-(n\cdot b)/3+(2\sqrt2/3)|P_{n^\perp}b|\). The checker verifies \(b_A\cdot b_L<0\) and \(3(b_A\cdot b_L)^2>|b_A|^2|b_L|^2\), and the corresponding inequality for \(B,M\). Thus \(L\) forces contact 0, deleting it at both \(A,B\); \(A\) has all three dedicated copies, so \(B\) either has an empty list or must conflict with \(A\) in a dedicated colour. The other pole is symmetric. At the roll aligning a dedicated planar site with the other pole's planar projection, the latter strictly dedicates: its cosine with the recycler is \((|u|^2-|.201H_0|^2)/(|u|^2+|.201H_0|^2)\in(0,1/\sqrt3)\). This gives the triangle deletion repairs in [MINIMAL_FAILURES.md](MINIMAL_FAILURES.md). The proof uses closed copies at the pole, not favourable tie-breaking.

**All-frame test and escape.** For each diamond site \(x\), let \(W_x\) contain all maximizing cone indices. By §2 the diamond is coverable iff at least one of the contact sets \(K=\{A\},\{B\},\{L,M\}\) works: require \(0\notin W_x\) for all \(x\notin K\) and \(W_x\cap W_z=\varnothing\) on each unit edge outside \(K\). These are precisely the maximal independent contact sets; any smaller allowed set can be enlarged to one of them. Combine this with the [chain predicate](../n6cov6/REVIEW_REQUEST2.md#1-exact-good-frame-predicate-including-ties); the two tests are independent because all cross distances are strict. The frame \(-H_j\), recycling index 0, repairs the whole input: extras \((D_2,D_1,C_0,C_0)\); chain as in the inherited roll-zero repair, with both cone copies of its tied site checked. This is not an all-frame obstruction. All extras and chain sites have strictly positive defects; by §3 there are no common-branch unit triangles in this input in **any** frame.

Replay from repo root: `PYTHONPATH=Borsuk/agents/n6cov6 python -B -O Borsuk/agents/n6cov7/diamond.py`. `--mutate` swaps the lenders in the two all-roll tests, rejecting at `all-roll recycle 0`.

## 2. Exact compact vertex-cover reduction (no branch copies)

For a fixed frame define \(Q\subset X\) as the closed union of the low domain and the high recycled domain. Let \(X_j\) be the high closed trace of dedicated cone \(j>0\) and \(X^i\) the closed nearest-contact cell \(i\). Put

- \(E_C\): unit pairs belonging to some common \(X^i\);
- \(E_D\): unit pairs belonging to some common \(X_j\).

**Equivalence.** A closed branch cover exists iff there is a compact \(S\subset X\setminus Q\) meeting every \(E_C\)-edge and containing no \(E_D\)-edge. We may restrict \(S\) to the active core (the endpoints of \(E_C\)). This statement is exact for every fixed frame, including fan, axial and height ties.

**From a cover.** For every \(j>0\) let \(F_j\subset X_j\) be the union of the compact dedicated parts over all contact maximizers. Enlarge each \(F_j\) to its closed \(r\)-tube in \(X_j\), retaining subunit diameter (leave empty sets empty). Define the compact set \(A=Q\cup\bigcup_{j>0}(X_j\setminus N_r^\circ(F_j))\), where the tube in the complement test is open. At any point of \(A\), **every** nearest label was used by the original cover: some branch is forced, or one high cone has no dedicated part there at all. Hence \(A\cap X^i\) has diameter \(<1\) for each \(i\). For small \(e>0\), \(N_e(A)\cap X^i\) still has no unit pair: otherwise a convergent sequence for \(e\downarrow0\) gives a unit pair in \(A\cap X^i\), since the cell is closed. Then \(S=X\setminus N_e^\circ(A)\) is compact, avoids \(Q\), and hits all \(E_C\)-edges. In each dedicated trace it is inside the enlarged \(F_j\) and so has no \(E_D\)-edge. Intersecting with the active core preserves these properties.

**To a cover.** Enlarge \(S\) by a sufficiently small closed tube in \(X\), still missing \(Q\) and subunit separately in every \(X_j\), by compactness and closedness (take a limit of a violating sequence for any failed trace). Use every applicable dedicated colour on its own branch there. Use every applicable contact colour, on its own branch, on the closed complement of the corresponding open tube. That complement misses \(S\), so has no \(E_C\)-edge. These compact pieces cover every branch. This works even if \(S\) was chosen only on the core; no unit check on a transverse tie requires extra point copies. Both proofs allow empty regions with empty tubes.

The compact parts have strict diameter slack. Small positive enlargements of the branch comparisons transfer the cover by the [reviewed tube argument](../n6cov6/REVIEW_REQUEST3.md#2-general-active-core-clearance-and-positive-enlargement); the compact hyperspace gives a uniform margin if every input admits a selector. There is no claim that mere exact-unit 2-SAT on an infinite set yields compact \(S\).

## 3. Every compact input has a generic frame excluding all common-branch unit triangles

**Claim.** For each admissible compact \(X\), the frames capturing three mutually unit points in one common nearest-contact cell and one closed transverse cone form a closed set of zero one-dimensional Hausdorff measure. This holds for all four cone choices, including the recycler. Consequently one subunit threshold and one positive comparison slack suffice to exclude this motif adaptively over the whole admissible family. This does not exclude unit triangles with distinct pairwise contact labels or longer obstructions.

**Rigidity.** For normalized tetrahedral sites \(v_i\), the cone of site \(v_i\) is generated by \(-v_k\), \(k\ne i\): the three comparisons with \(v_i-v_k\) are \(4/3\) times the corresponding ray coefficients. Thus the dot with the site is at least one third of the norm, with equality only on the extreme rays or at zero. Write \(d_
u=R^2-|x_\nu|^2\), \(D=\sum_\nu d_\nu\) for a captured triangle. The unit-edge identity gives \(|\sum x_\nu|^2=9R^2-3-3D=R^2-3D\), hence \(D\le1/8\). The two cones give, by Minkowski in the two norm coordinates,
\[
 |\sum x_\nu|^2\ge\frac{(\sum |w_\nu|)^2+(\sum|b_\nu|)^2}{9}\ge\frac{(\sum\sqrt{R^2-d_\nu})^2}{9}\ge R^2-D.
\]
So \(D=0\) and all bounds are equalities. The norm-coordinate vectors are equal (proportional by equality in Minkowski and of norm \(R\)). Each nonzero coordinate projection is on an extreme ray of its cone. Their sums must be parallel to their respective sites, so for each nonzero projection block the three equally long rays are distinct, using independence and that the three ray generators sum to the site. The axial length \(a\) satisfies \(Ra\le1/8\) by the contact at the other end of its ray. Thus \(0\le a\le R/3\) and the transverse length \(b(a)=\sqrt{R^2-a^2}\ge1/\sqrt3\). In particular the branch captures only saturated triangles and only on transverse cone seams.

**Compatible orientations.** Fix the nearest label and order its three axial rays \(r_k\). Let \(s_k\) be the three unit extreme rays of one reference transverse cone, in a fixed order. Any captured triangle has the form \((a r_k,b(a)F s_k)\), \(k=1,2,3\), \(F\in O(3)\); at \(a=0\) either ordering can be recorded. The pairs \((a,F)\) that occur in \(X\) form a compact parameter set. Compare two of them, \((a,F),(a',F')\), put \(U=F^{\mathsf T}F'\), \(H=U-I\). Off-diagonal distances across the two triangles are \(\le1\), hence for \(k\ne l\)
\[
 s_k^{\mathsf T}Hs_l\ge-\frac{(a-a')^2+(b(a)-b(a'))^2}{6b(a)b(a')}\ge-(a-a')^2.
\]
Here the axial ray dot is \(-1/3\); \(b\ge1/\sqrt3\) and \(b\) is 1-Lipschitz. The symmetric part of \(H\) is \(-H^{\mathsf T}H/2\). Apply the last bound in both off-diagonal orders: each off-diagonal evaluation of the skew part on the \(s_k\) has absolute value at most \((a-a')^2+\|H\|^2/2\), and the diagonal vanishes. The matrix of rays has smallest singular value \(1/\sqrt3\) (their Gram matrix has off-diagonal \(-1/3\)). Therefore the operator norm of the skew part is bounded by \(9((a-a')^2+\|H\|^2/2)\), using the three-by-three maximum-entry norm bound. For \(\|H\|\le1/10\) this gives \(\|F-F'\|=\|H\|\le18(a-a')^2\).

Cover \(O(3)\) by finitely many patches of diameter \(1/10\) and split the \(a\)-interval into intervals of length at most \(h\). In each patch and interval with a representative, the other orientations are within \(18h^2\) of it. Thus \(O(h^{-1})\) balls of diameter \(O(h^2)\) cover the orientation image; its one-dimensional Hausdorff measure is zero. The actual bad frames are the union of these compact images over the four nearest labels and right multiplication by the finitely many symmetries mapping the reference cone and ray order to the tested ones. Such a closed union has empty interior, since every open set of frames contains a nonconstant smooth arc.

**Uniformity for this motif.** If no uniform threshold and comparison slack work, take admissible \(X_m\) failing at \(1-1/m\) and slack \(1/m\), then a Hausdorff limit \(X\). Keep one exact triangle-free frame of \(X\). In that frame the alleged violating triples have a subsequence with fixed branch and convergent vertices. Their limits give a common-branch unit triangle, contradiction. This is a uniform clearance of the motif alone, not a full-list diameter bound.

**Why the common label matters.** A triangle in \(E_C\cap E_D\) with three pairwise shared nearest labels but no common one can persist on an open set of frames. In the axial simplex coordinates choose \(\lambda_A=(1,1,0,0)/2\), \(\lambda_B=(1,0,1,1)/3\), \(\lambda_C=(0,1,1,1)/3\), all with zero defect. Use respective transverse heights \(1/2,1/\sqrt3,1/\sqrt3\). To specify directions, select a dedicated cone with extreme rays \(r,s,t\) and set
\[
 v=\tfrac{\sqrt3}{2}(s+t),\quad u=\sqrt{3/8}(s-t),\quad e=(v+r/40)/|v+r/40|,\quad c=-r\cdot e.
\]
The norm \(N=|v+r/40|<1\) and \(1/2<c<1\): for the lower bound square and use \(1/12-3/(80\sqrt3)+3/(4\cdot40^2)>0\). Take
\[
 \widehat b_B=e/\sqrt3+\sqrt{2/3}u,\quad \widehat b_C=e/\sqrt3-\sqrt{2/3}u,\quad
 \widehat b_A=-e/2+\frac{\sqrt3(r+ce)}{2\sqrt{1-c^2}}.
\]
These are unit. The coefficients of \(s,t\) for the first two are \((1/N\pm1)/2>0\), and both have positive \(r\) coefficient. The last has positive coefficients of \(r,e\) since \(c>1/2\). Thus all three are strictly in the same dedicated cone. Their directional dots are \(-1/(2\sqrt3),-1/(2\sqrt3),-1/3\) for \(AB,AC,BC\). These give unit edges by the exact identity \(|x-y|^2=1-\lambda_x\cdot\lambda_y-2b_x\cdot b_y\). All contacts are compatible by simplex nonnegativity and the heights give the stated zero defects. In the chosen cone at most one point can dedicate and at most one can contact on every branch, by the two edge types. Thus the full rule fails in an open set of frames. Recycle along \(\widehat b_A\) to repair: both other points strictly avoid recycling, and in its perpendicular plane their projected cosine is \((-1/3-1/12)/(1-1/12)=-5/11\). Align a dedicated planar site with \(B\)'s projection; \(C\) cannot share its cone. Use contacts on \(A\), dedicate \(B,C\), and keep the four contacts. Every tie is covered. This exact limit on §3 is not an all-frame obstruction.

## 4. Positive-axis borrower criterion for a compact core

Let \(L\subset X\) be compact with nonzero transverse projections whose normalized directions are within chord distance \(1/36\) of a unit \(n\). Let \(S\) be its actual common-nearest unit neighbours (some lender and some shared label per loan). Suppose \(S\) hits every \(E_C\)-edge. Recycle along \(n\). Then every point of \(S\) is strictly dedicated-eligible, and every unit pair in \(S\), even with **different** lenders and different nearest labels, has planar projections onto \(n^\perp\) making an angle \(>90^\circ\). If the roll arcs of those unit pairs leave a gap, the compact vertex-cover criterion gives a closed cover. In particular **at most four unit links of projected angle \(\le120^\circ\)** suffice, regardless of the number of borrowers or passive points.

**Proof.** \(S\) is compact by projection and strictly high by the reviewed low-point bound. Write \(d_x=R^2-|x|^2\), \(q_x=b_x\cdot n\), \(u_x=b_x-q_xn\), \(G(d)=1+4d-2d^2\), and \(A_x=G(d_x)/(12R)\). On each loan the [pair identity and bound](../n6row4/REVIEW_REQUEST.md#1-two-exact-pair-inequalities) imply that the dot of \(-b_x\) with its lender's unit direction is at least \(A_x\), using that \(G\) increases on \([0,3/4]\). Thus \(-q_x\ge A_x-R/36>0\), so \(x\) never recycles. On any unit link \(xz\), the shifted identity gives \(b_x\cdot b_z\le2d_xd_z\), without a contact assumption. Also \(D=d_x+d_z\le1/4\) by \(|x|^2+|z|^2\ge |x-z|^2/2\). Since \(G(d)\ge1+7d/2\) on \([0,1/4]\),
\[
 A_xA_z-2d_xd_z=\frac{G(d_x)G(d_z)-108d_xd_z}{54}
 \ge\frac{1+7D/2-383D^2/16}{54}\ge\frac{97}{13824}.
\]
The quadratic is concave, so test \(D=0,1/4\). Also \(A_x+A_z\le(2+4D)/(12R)\le1/(4R)\), hence \(q_xq_z-2d_xd_z\ge97/13824-1/144=1/13824\). Therefore \(u_x\cdot u_z<0\), with neither projection zero. The dedicated planar centres are \(120^\circ\) apart and their longitudinal scores have the same coefficient, so the cone traces on these borrowers are exactly their closed azimuth sectors. For unit link angle \(\theta\in(90^\circ,120^\circ]\), both directions in one sector forbid a closed roll arc of length \(120^\circ-\theta\) modulo \(120^\circ\); larger angles forbid none. Include the singleton at equality. The actual union is closed by compactness, and four arcs of length \(<30^\circ\) cannot exhaust it. For an infinite set require a gap in the actual union, not a sum treating uncountably many singletons as negligible. This gives positive enlargement for each covered compact input via §2, and a common margin on any compact family satisfying the criterion; bare point or arc counts under Hausdorff limits are not claimed to be stable.

## 5. Remaining gate

For some frame, select a **compact** vertex cover of \(E_C\) away from recycling and with no \(E_D\)-edge inside it. One sufficient missing lemma is a borrower cover with a gap in the joint roll footprint beyond the single-cap hypothesis; the general criterion also allows vertex covers not generated by one loan wave. Generic triangle clearance removes only unit triangles with one axial label and one cone, and the diamond shows that even an input with none of those triangles can violate the cover criterion in some orientations. Different-contact ties, alternating paths and arbitrarily long near-unit conflicts remain on general compact cores.
