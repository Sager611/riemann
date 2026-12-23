# Open5: guarded simultaneous extension

**Review requested.** Uniform five-covering reduces to one finite implication, **G5** (open). Branch-free thickening is dense in the residual row; that exact obstruction is to an activation premise and an offset-only rule, not to unrestricted five-covering.

## Parent and range

[TREE](../../TREE.md), [LEDGER](../../LEDGER.md) and [n4](../../dims/n4.md) use [Settle4.borsuk4_iff_open_365](../t4dep/lean/T4PFinal.lean): Borsuk4 ↔ Open3 ∧ Open4(365/1000) ∧ Open5(3/8). [Open5 and ContactRep](../lean6/Route6.lean) quantify **every** compact diameter-one $K\subset\mathbb R^4$, every minimum ball $B(c,R)$, $3/10\le R^2<3/8$, a positive affine-independent five-contact representation and **no** three- or four-contact representation. Other sphere contacts may exist. The output is five parts of diameter strictly below 1, without fixed labels. The audited all-type floor $773/2500$ removes the lower band ([R111](../../rounds/R111.md)); the all-input residual starts at $R^2>773/2500$. Accepting the Dec 15 external certificates further restricts it to $0.30922<R^2<0.36635$ ([literature](LITERATURE.md)); neither floor replaces the Lean parent statement.

## First falsification: branch-free inputs are dense

Centre $K$ at 0, let $B$ be the closed unit ball, and put $K_e=(K+eB)/(1+2e)$ for $e>0$. The upper diameter bound is attained by adding opposite offsets to a unit pair. If $x+u$ and $y+v$ attain diameter on $K+eB$, equality in
$$
|(x-y)+u-v|\le |x-y|+|u|+|v|\le1+2e
$$
forces all summands to point in the same direction and $|u|=e$. Fix **any** decomposition $x+u$: the direction $u/e$ determines the only possible diameter partner. Thus $K_e$ has **no** branch sites, for all choices of offset and unit witnesses; no convexity assumption is used.

For every centre $a$, the farthest distance on $K+eB$ is $e+\max_{x\in K}|a-x|$ (choose a radial offset at a farthest point). The minimum centre stays 0 and $R_e=(R+e)/(1+2e)$. Equality at 0 identifies the new contacts exactly as the old ones multiplied by $(1+e/R)/(1+2e)$, preserving weights and all contact representation counts. Since $R>1/2$, $R_e$ approaches $R$ from below, so each residual input is a Hausdorff limit of such inputs within the same row and radial range. Finite nets containing the five transformed contacts and a unit pair also preserve radius, type, and branch emptiness. Taking the branch core cannot commute with taking this limit.

**Quantitative activation scale.** For $t\in[0,1]$, any $x\in B_{t,\delta}(K_e)$ satisfies $\delta^2\le4(1+e)(1-t^2)/e$. In unnormalized coordinates fix the offset $u$ of the first endpoint. Each near-unit chord equals $a+u$, with $\|a\|\le A=1+e$ and $\|u\|\le e$. Put $D=A+e$. Expanding squares gives $\|ea-Au\|^2=D(e\|a\|^2+A\|u\|^2)-Ae\|a+u\|^2\le AeD^2(1-t^2)$. Hence each normalized chord is within $\sqrt{A(1-t^2)/e}$ of $u/e$; subtract the two chords and apply the triangle inequality. The control below has fixed witness separation and $1-t^2=O(e)$, so the defect scale cannot be improved to exclude activation by a cutoff independent of $e$.

**Offset-only rule fails uniformly.** Such a rule can split each $K_e$ strictly: on $B$, label by the maximum of $v_1,\ldots,v_4,-\sum_j v_j$, retaining every tie. Each of the five closed masks contains no antipodal unit pair (a shared max for $v$ and $-v$ forces all five scores equal, hence $v=0$), so their diameters have a common bound $d<2$. Scaling masks into $eB$ gives cutoff $(1+ed)/(1+2e)<1$. Conversely every nonempty mask $V_i$ contributing $(K+V_i)/(1+2e)$ contains a fixed offset and thus contributes one entire translated scaled copy of $K$, of diameter $1/(1+2e)$. **Every** choice of these masks fails to give a common cutoff below 1 as $e\downarrow0$. This does not restrict assignments depending on base sites.

## G5: one finite simultaneous implication

For $L$ define
$$
B_{t,\delta}(L)=\{x\in L:\exists y,z\in L,\ |x-y|,|x-z|\ge t,\ |y-z|\ge\delta\}.
$$
Let $\mathcal F$ be the finite diameter-one inputs in the chosen Open5 range, centred at 0, and $\mathscr H$ their nonempty Hausdorff closure in the common closed radius-one ball. Every compact row member belongs to $\mathscr H$: finite nets may contain five marked contacts and a unit pair, retaining the minimum ball and excluding smaller reps.

> **G5.** There is $T<1$ such that for every $\delta>0$ there is $t<1$ such that every $L\in\mathcal F$ has one five-colouring of **all** $B_{t,\delta}(L)$ with monochromatic distances at most $T$. Quantifiers: $\exists T\,\forall\delta\,\exists t\,\forall L\,\exists$ one colouring.

**Finite-size test for G5.** When testing a candidate $0\le T<1$, it suffices to require the displayed implication for inputs of size at most $7+3\lceil 4/\gamma\rceil^4$, $\gamma=(1-T)/8$; the conclusion then uses $T+2\gamma<1$. Indeed mesh $[-1,1]^4$ by cubes of side at most $\gamma/2$, choose one guarded representative per occupied cell, and retain both of its witnesses. Adjoin five positive contacts and a unit pair. This one finite subset remains in the exact row (neither smaller contact rep can appear by restriction) and all representatives stay guarded at the same $(t,\delta)$. Colour them jointly, then copy the labels to their cells. This bound is independent of $t,\delta$, but not of the tested margin; bounding cardinality without testing that margin is not a proof.

**Equivalence.** G5 holds iff there is one strict five-cover cutoff for the row, equivalently for its full closure. Necessity: restrict any such colouring to the guarded sites. A uniform cutoff on the row transports to the closure with any fixed slightly larger subunit cutoff, by pulling labels back through nearby points.

For sufficiency fix any $K\in\mathscr H$, let $D(K)$ be its sites with two distinct unit partners, $B(K)=\overline{D(K)}$, and take $T<S<1$. Choose a finite open $\eta$-net of $B(K)$ centred in $D(K)$, with $\eta=(S-T)/8$ (empty net allowed). At each centre choose a pair of witnesses; take $\delta>0$ so every chosen gap is at least $2\delta$. Obtain $t$ from G5, then take **one** $L\in\mathcal F$ at Hausdorff distance $e<\min(\eta,(1-t)/4,\delta/4)$ from $K$. Approximate all centres and witnesses in that $L$: triangle inequalities give both distances above $t$ and the witness gap above $\delta$. Label the centres by the single colouring of the **whole** guarded set, then label each site of the core from a nearby centre. Same-label distances are at most $T+2\eta+2e<S$. The proof never assumes convergent witnesses, independent branch assignments, or preassigned boundaries.

Apply the [branch extension theorem](../borsukloans/REVIEW_REQUEST_BRANCH.md) to $K$: splitting $B(K)$ implies splitting $K$. This uses compactness and diameter 1, not persistence of the marked contact type. In that theorem, a unit direction identifies its ordered endpoints: two crossed squared distances sum to $2+2|x-x'|^2$, forcing uniqueness, and compactness gives continuity. A short core cover can be closed and thickened with no fivefold intersection, by covering dimension at most 3 of the convex-hull boundary. Take the difference of the endpoints' bump-label vectors and subtract its mean. The supports are disjoint on a unit edge, and the odd field is nonzero on directions incident to the core; it has the same max labels at every edge from a given core site. Extend the field to a nonzero odd field on the direction sphere fixing those directions (fine antipodal triangulation, generic linearly independent vertex values, blend off the prescribed set). Off the core each site has at most one unit partner. The resulting max-label sets are compact, cover all endpoints, and contain no unit edge. Enlarge them slightly; the remaining compact set has distance strictly below 1 to all of $K$, and can be added to one colour. This topological ingredient is separate from the Lean bridge.

If $K$ has cutoff $s_K<1$, every set at Hausdorff distance $h<(1-s_K)/4$ has cutoff at most $(1+s_K)/2$ by pulling back labels. The hyperspace $\mathscr H$ is compact, so the finite subcover gives one strict cutoff for **all** inputs. The argument covers endpoint limits, lost contacts and activated branches directly; it assumes no Open3 or Open4 conclusion.

## Exact asymmetric control and repair

Let $R=\sqrt5/4$, $h=\sqrt{11}/16$, $g=7/16$. Take the radius-$1/2$ circle in the last plane and contacts $p_0=(R,0;0)$ and $p_i=(-R/2,\sigma_i h;gd_i)$, with $\sigma=(1,1,-1,-1)$ and $d=((1,0),(-1,0),(0,1),(3/5,-4/5))$. Their unique affine balance is $(9,3,6,4,5)/27$ (the last coordinates give $w_3=4w_4/5$, $w_2=w_1+3w_4/5$; the first two and sum determine the rest). Thus the contacts are affine independent with positive weights, and are the only sphere contacts. Weighted averaging of squared distances to any centre gives minimum radius $R$ and excludes smaller reps. Contact squared distances are at most $15/16$: to $p_0$ they are $3R^2$; same-sign pairs give $4g^2,18g^2/5$; opposite signs give at most $4h^2+16g^2/5$. Circle-contact squared distances are at most $R^2+1/4+g=1$ with equality exactly at $a_i=-d_i/2$ for $p_i$, $i\ne0$; $p_0$ has none. Circle-circle unit pairs are antipodes. There are exactly four branch sites $a_i$; $a_1a_2$ is an edge, and all four branch witness gaps squared equal $1/8$.

Independent stars with a single shared preassigned centre label cannot be combined (opposite $a_1,a_2$). Every thickened $K_e$ instead has no exact branches. Yet for all small $e>0$, the central copies retain all former unit chords at distance $1/(1+2e)$, and all four witness gaps exceed $1/4$ when $e\le1/64$. They activate simultaneously in the actual Open5 limit, not by witness coalescence or a free tie. The squared radii stay in the external residual for this entire range.

**Repair:** use three closed circle arcs of width $2\pi/3$ (ties retained) and one contact class (fifth empty). Squared diameter is at most $\max(3/4,15/16)=15/16$. Thicken each base class, rather than assigning offsets alone. For $0\le e\le1/64$, the common cutoff is at most $(31/32+2e)/(1+2e)\le32/33$, including the compact limit. This explicitly reassigns labels across the failed template.

**Actual lower-type limit:** use the same circle and radius, equilateral unit triples $u_0,u_1,u_2$ and $d_1,d_2,d_3$ in the first and last planes, contacts $(\sqrt{R^2-s^2}u_0,sd_j)$ for $j=1,2,3$ and $(Ru_1,0),(Ru_2,0)$ for $0<s\le1/16$. The first three share total weight $R/(R+2\sqrt{R^2-s^2})$; the last two split the rest. In an affine dependence the last plane forces the first three coefficients equal, the $u_1-u_2$ component forces the last two equal, and the sum and $u_0$ equations force zero. Contact squared distances are bounded by $\max(3s^2,3R^2)$; circle-contact ones by $R^2+1/4+s<1$. These Open5 inputs converge to a three-contact input when the first three contacts merge.

## Check scope

- [Guarded.lean](Guarded.lean): guarded transfer and hyperspace uniformization, with branch extension explicit as a premise.
- [Thickening.lean](Thickening.lean): unique diameter partner after normalization, squared directional defect, and offset-only lower bound.
- [Control.lean](Control.lean): rational distances, exact unit graph and branches, unique weights, and interior radii. Circle arcs and contact geometry as above are paper proofs.
- **First missing implication: G5** on the residual finite family; no unrestricted Borsuk conclusion from a failed mask or frozen label.
