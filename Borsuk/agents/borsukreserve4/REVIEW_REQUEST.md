# Open3 · joint split relation and guarded pin paths

**Submitted for review.** On the same compact active kernel, the own-gate and one-mark guarded-switch test is exactly a joint return-bit feasibility test. For coherent common fans near the equilateral endpoint, geometry reduces it to forced alternating pin paths; unpinned cycles cannot obstruct it. Independent phases need not give a pairwise return relation: the exact nine-site example below has a genuine ternary guard. It **does** have a joint choice after rephasing. No universal fan choice is claimed. [Parent and limit audit](AUDIT.md) · [Lean](Joint.lean) · [Checks](CHECKS.md).

## 1. One compatible datum, two relations

Use the [Open3 row](../borsukorbit/REVIEW_REQUEST.md#1-row-and-activation): $1521/5000\le r\le1/3$, compatible compact closed marks $K_i$ above the $1/4$ transverse cut, and three supporting contacts in $W$. Write $L=2\pi/3$. Work on $I_i=\{x\in K_i:\exists w\in K_i,\ |x-w|=1\}$ with actual slack $\lambda_i(x)=\min_{w\in K_i,\ |x-w|=1}(\phi(x,w)-L)$. Same-mark unit pairs have angle at least $L$; $\lambda_i$ is lower semicontinuous by witness extraction. Tags are independent at owner ties.

Fix closed $L$-slots in each mark, no same-mark unit pair in any slot. Phases and reserve orders may vary by mark. For each marked reserve incidence $v$, let $a_v$ be its angular distance from the adjacent own boundary, measured within that slot; write $\lambda_v$ for its actual slack. Call the two physical shoulders $+$ and $-$, independently of their reserve labels. For each reserve label $\ell$, choose an optional switch mark $j_\ell$. The guard uses the opposite reserve **after** returns and **before** switches.

For one **common** angular clearance $\epsilon>0$, set $h_v=a_v+\epsilon$. A return-bit set $R$ must obey:
\[
v\in R\ \Rightarrow\ h_v\le\lambda_v,\qquad
v,w\in R\text{ on opposite shoulders of the same mark}\ \Rightarrow\
h_v+h_w\le \max(\lambda_v,\lambda_w). \tag{1}
\]
At a reserve–reserve seam both costs are $L$, so neither return is permitted. An own–reserve seam has cost zero and remains a closed incidence; gate clearance still requires positive slack.

For each $\ell$, intersect (1) with these clauses on **the same bits**. For every unit pair $uv$ in its full reserve union:
- If neither endpoint belongs to $j_\ell$, impose $R_u\lor R_v$.
- Otherwise there is exactly one candidate $s\in\{u,v\}$ of that mark. For **every** opposite-reserve incidence $w$ with $|s-w|=1$, impose $R_u\lor R_v\lor R_w$. With no such neighbour there is no clause.

The two relations share the phase/order tuple, $\epsilon$, and the return bits, not just projected angular gaps or endpoint counts. The intersection is exactly the admissible split/guard test, as proved next. In particular neither reserve gets to charge the slack of its own witness independently.

## 2. Exactness, and the aligned pin-path theorem

**Split.** Necessity of (1) follows from monotonicity of the two reaches and their sum bound at the larger slack. For sufficiency, in each mark put
\[
 f^+(t)=\sup\bigl(\{0\}\cup\{h_v-(\lambda_v-t)_+:v\in R\text{ on }+\}\bigr),
 \qquad f^-(t)=t-f^+(t),\quad 0\le t\le\pi-L.
\]
The supremum is finite. The first reach vanishes at zero and is nondecreasing and 1-Lipschitz, as are the individual ramps with the constant zero. Thus both reaches are continuous and nonnegative. At any selected minus incidence $w$, (1) gives $h_v-(\lambda_v-\lambda_w)_+\le \lambda_w-h_w$ for all selected plus incidences $v$. Both shoulders therefore realize every indicated strict return. This applies to infinite traces, not just to finite demand lists.

**Guard.** If the edge is not returned, the uniquely eligible endpoint can switch iff all its opposite unit neighbours return. Distributing this condition gives precisely the displayed clauses. With genuine open return neighbourhoods whose closures stay in the gate, the clearance has a positive minimum on their compact closed-slot traces: reach minus cost is lower semicontinuous. Hence any successful gated test gives feasible bits for some $\epsilon>0$.

Conversely, construct the reaches from (1). All selected returns lie in the relatively open gates. For each unit pair in a reserve, either a gated endpoint can be returned, or its switch candidate has all its opposite neighbours in the opposite gates. In the first case choose an open neighbourhood of the endpoint with closure inside its gate on the active trace. In the second case the unreturnable opposite trace (outside the full open gates) is compact. Its unit relation to the switch source is closed; choose an ambient open ball whose closure on the source slot trace is disjoint from this relation. The opposite unit neighbours of that closure form a compact subset of gates and can be covered by finitely many return neighbourhoods with closures inside the gates. Each chosen source neighbourhood deals with an open neighbourhood of the edge in the compact pair set. A finite subcover, for both reserves, gives the union of all needed own returns. Remove the open return sets and add their closures to own. A unit pair in the enlarged own trace having a returned endpoint would have lifted angular separation strictly below $L+\max(\lambda_x,\lambda_y)$, by (1)'s monotonicity bound for the reaches; the original own slot was safe. For each switch remove its open source neighbourhood and add its closed intersection with the post-return source to the opposite reserve. The incoming trace is from one mark in one originally safe slot. Its guard avoids the entire opposite post-return trace, so also its unswitched subset. Both final reserves are safe simultaneously. All operations are tagwise open removal and closed addition and preserve coverage. This argument also covers exact seam incidences. Equivalently, if the full open gates pass pointwise, finite neighbourhoods constructed this way supply the single clearance required by (1).

**Aligned phases near $r=1/3$.** Require one common fan including reserve order. At $r=1/3$ scale by $\sqrt3$. The contacts are equilateral: circumcentre containment gives consecutive gaps $<\pi$ (an antipodal pair violates the cap), and the cap forces each gap at most $L$. For $x=(u,b)$ write $\delta=1-\|x\|^2$. The three contact caps give $u\cdot p_j\ge-(1+\delta)/2$, hence $u$ lies in $(1+\delta)\operatorname{conv}\{p_j\}$. For a unit edge $xy$ (squared distance $3$ in these coordinates) with the other deficiency $\delta'$, convexity gives $u\cdot u'\ge-(1+\delta)(1+\delta')/2$. Thus $2BB'\cos\phi\le\delta\delta'$. The squared distance bound $3\le2(\|x\|^2+\|y\|^2)$ gives $\delta+\delta'\le1/2$; $BB'\ge3/16$, so $\cos\phi\le1/6$. Compactness of the contact and two-point data with the closed patch cut gives some closed top sub-band on which every unit patch edge has $\phi>60^\circ$: otherwise extract a sequence at $r\uparrow1/3$ with $\cos\phi\ge1/2$.

Two return-eligible incidences in a common reserve lie within $60^\circ=\pi-L$ of its own boundary. Consequently at most one endpoint of a same-reserve unit edge can survive the unary budget cuts (1). After substituting those cuts, each clause is empty, unary, or binary across opposite reserves. Negative budget clauses are across opposite reserves too. Flip the bits in reserve 4. Every binary clause is now a directed implication (guard clause 4→3, budget clause 3→4); unary clauses pin true or false. **Exactly:** after empty clauses, failure iff a true pin reaches a false pin along a finite directed path. Necessity follows by propagation; sufficiency sets exactly the vertices reachable from true pins to true. The path alternates the two types. Cycles, even at unbounded incidence count, do not obstruct without a pin path. This excludes cycles as autonomous obstructions, not geometric directed cycles as subgraphs.

**Rotations.** For finite data, cut each phase circle at the three translated bearing events per site, keeping both open arcs and point strata. The graph and actual slacks do not change; labelled incidences are constant in each stratum. For fixed return bits and switch marks, (1) is affine in the phases and the shared clearance on each unwrapped chart. Thus these clauses and inequalities give an exact all-rotation test (with freely chosen orders); no fixed angle or one order suffices. No bounded-witness assertion for the phase search on general compact data follows.

## 3. Real ternary guard

Use $ij=(e_i-e_j)/\sqrt6$ in the four-space $\sum z_i=0$. Contacts $01,13,30$ have barycentre zero, mutually unit distances, squared radius $1/3$. Take the six sites $X=23,\ Z=12,\ Y=34,\ P=42,\ H=41,\ K=04$. No opposite arcs occur; unit pairs are consecutive directed arcs. The full patch unit graph is
\[
XZ,\ XY,\ XP,\ ZH,\ YP,\ YH,\ PK,\ HK.
\]
Owners are respectively $1,1,2,2,0,0$; $P$ is a polar tie, here marked 2 only. The actual unique same-mark witness pair in each mark is $XZ$, $YP$, $HK$. Norms, all pair distances, owner scores and the transverse cut are checked in Joint.lean.

In the transverse axes proportional to $(0,0,1,0,-1)$ and $(-2,-2,3,-2,3)$, write $\alpha=\arctan\sqrt{5/3}\in(45^\circ,60^\circ)$. Bearings in site order are $(\alpha,180^\circ+\alpha,-\alpha,180^\circ,180^\circ-\alpha,-\alpha)$. Below use degrees. Put $a=(60-\alpha)/2$. Own-slot **ends** in marks 0,1,2 are $-\alpha,\alpha-30,-\alpha-a$, with reserve 3 following own in all marks. The two closed reserve traces are $(X,Y,K)$ and $(Z,P,H)$; $K$ is also in own at its exact seam. The six return costs are $(30,30,a,a,60,0)$ and the corresponding actual slacks $(60,60,2a,2a,60,60)$. A sufficiently small common $\epsilon>0$ makes each of $X,Z,Y,P,K$ individually possible, but excludes both ends of each actual witness pair by (1); $H$ is ineligible. One may also decrease the mark-0 end by $0<d<30^\circ$ to make all incidences strict; the arguments below still hold.

| Return set | Joint repair (switch mark 1 available in both reserves) |
|---|---|
| $\{X\}$ | Switch $Z$ from 4 to 3; its only opposite unit neighbour $X$ returned. |
| $\{Y,Z\}$ | Both reserve clashes removed by returns. |
| $\{Z,P\}$ | Return the actual witnesses of $X,Y$ together; switch $X$ from 3 to 4 since both its opposite unit neighbours returned. |

The majority mask $\{Z\}$ fails **even with free switch marks**: $XY$ remains in reserve 3, and both endpoints meet $P$ in reserve 4. Reserve 4 itself is safe after the return. More sharply, the three unary premises $\neg R_X,\neg R_Y,\neg R_P$ are jointly inconsistent and every pair is extendible by the table. The centered unit triangle $XYP$ gives the common guard, and $P$ is genuinely active via $Y$, while $X$ is active via $Z$. Deleting $P$ deactivates $Y$, so an inactive approximation cannot certify this constraint. The second clash $ZH$ uses the same patch and actual witnesses, not a separate local sample.

Any relation defined by unary/binary Boolean clauses, even with existential auxiliary bits, is majority-closed: a clause false at the majority would be false in one of the three witnesses, since two strict majorities intersect. Projection preserves the property. So the per-phase return relation with guarded switches is not generally representable by an alternating 2-SAT chain. This does not refute an algorithm that branches on higher-arity clauses or controls phases geometrically.

**Free-phase control.** The coherent common fan with own slot $[120^\circ,240^\circ]$ needs no gates or switches. In fact it works on **every compatible subset** of the root sites containing these contacts, with arbitrary eligible marks at ties: other support–support arcs are antipodes of contacts; any patch unit pair through an outside index has angle $180^\circ$, or $180^\circ-\alpha$ if one arc is polar. Unit pairs through a support index between the two distinct outside indices have bearings either $\{-\alpha,\alpha\}$ (split at zero) or $\{180^\circ-\alpha,180^\circ+\alpha\}$ (both in own but in different marks, one entering and one leaving that support index). Thus neither reserve has a unit pair. This excludes an all-rotation obstruction in this root family without selecting one prescribed failing rule.

## 4. Remaining implication and strict cutoff

Discharged here, subject to review: existence of a single admissible split and all guard neighbourhoods **given the joint clause test** on one exact marked limit. For aligned top-band data this replaces the split test with empty clauses and true-to-false pin reachability. Still open: for **every** compatible compact marked limit in the row, some phases, orders, switch marks and one positive clearance make **both** relations pass (or an unrestricted closed selection bypasses this rule). Even in the aligned top sub-band, no proof supplies a phase avoiding all pin paths for arbitrary multiplicity.

If the test passes at every Hausdorff limit of a family, take its finitely many open removals and associated closed additions at a limiting datum and apply the **same** slots and neighbourhoods at $T_n\uparrow1$. A failure in a final active colour yields two endpoints and their two original same-mark activation witnesses along the sequence. Extract all four together in the limiting closed marks. Slot membership, open-removal complements and closed additions persist, contradicting the limiting safety. Inactive sites can take own since they have no marked $T_n$-far neighbour; the same-owner exterior wall is below .999. This yields one physical cutoff $T<1$ for the family and hence the bounded-set statement by closure and restriction. The angular clearance is per limit, not a presumed common physical cutoff. Passing all high-band marked limits would combine with [the low band](../../rounds/R106.md) to give Open3. This conditional bridge is not the R108 fixed-.999 loan theorem or an unconditional Open3 proof.
