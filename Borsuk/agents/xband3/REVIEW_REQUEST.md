# Open3 below the endpoint — exact obstruction and all-pairs transfer

**Review requested.** Check §§1–4, especially quarter-rule scope, all distances in the repair, the loss constants, and coverage at box faces. No new patch certificate or Lean check claimed.

## Setting

Let `a = 1521/5000 = 0.3042`, `R = 1/√3`, `a ≤ r ≤ R²`, `s = √r`, `e = R²−r`. A finite admissible set X has diameter ≤ 1, lies in B̄(0,s), and contains three distinct contacts P on its sphere with 0 strictly inside their planar triangle. Write `ℝ⁴ = W ⊕ Π` for the contact plane and its orthogonal complement; `x = (u,b)`. These contacts force the smallest ball: the positive weighted average of their squared distances to c is `r + |c|²`. A smaller contact number is impossible since `2s > 1`.

## 1. Falsifier: the literal two-edited-quarter rule fails arbitrarily near the endpoint

For every `a ≤ r < 1/3` there is an exact nine-point admissible X with three unit chords between noncontacts, each chord's two b-components on the same nonzero ray, the three rays 120° apart. Consequently no rule that colours all noncontacts by four half-open b-quarters except for moves from at most two quarters to colour 5 can split this X. This includes a literal extension of Theorem R (even allowing arbitrary choices about which points to move from those two quarters). It is not an obstruction to arbitrary five-colouring.

**Construction and check.** In W take `p₀ = (−s,0)`, `p± = (s/2, ±√3 s/2)`. Put `d = s/2−e/s`, `2h² = e/4−e²/r > 0` (since `e < r/4`). With v₀,v₁,v₂ unit rays 120° apart in Π, include the pair `((d,±1/2),h v₀)` and its W-rotates through 120° and 240° with b-components `h v₁`, `h v₂`. Their squared norms are `d²+1/4+h²=r−h²`, so P are the only contacts. The contacts' pair distances are √(3r); each added point has squared distances to the contacts bounded by `3r−2e = 1−5e` (to p₀ in the unrotated case) and `2r−ds+√(3r)/2 = (1−e+√(1−3e))/2 < 1` (maximum to p±). Its own chord has length 1. To check cross-chord distances, relative to contact angles each chord joins consecutive slots (counterclockwise gap 120°), with its first endpoint turned back by ε and its second turned forward by ε, `ε = arctan(1/(2d))−60° ∈ (0,30°)`. Distinct chords' endpoints have W angular separation ≤ 120°: at one slot it is ≤ 2ε; at consecutive slots the only sign pattern increasing 120° is the two endpoints of that very chord. Their W radii agree, so `|u−u′|² ≤ 3(r−2h²)` and `|b−b′|² = 3h²`. Thus all cross distances are < 1. Each ray is in one quarter for every half-open convention; the three rays occupy three distinct quarters, leaving one unit chord untouched. As r tends to 1/3 these examples approach the equilateral triangle; that triangle itself splits by the quarter rule. This shows failure of the literal rule, not failure of metric transport.

## 2. Transfer: preserve every old pair at one exact scale

**Claim.** For every X as above there is an admissible endpoint set `Y = {x/g : x∈X} ∪ Q` in the same centred frame, with Q a unit equilateral triangle and `1 ≤ g ≤ 1+(11/2)e`. Hence `|x/g−y/g| = |x−y|/g` for **every** old pair. An endpoint five-colour bound `T₀ < 1` becomes `g T₀ ≤ (1+(11/2)e)T₀ ≤ T₀+√e`. For a nonzero strict margin require `g T₀ < 1`. The Hausdorff distance is at most `(18/5)e` (radius gives the lower bound `R−s` even after rigid motions).

**Alignment.** The three successive contact gaps θᵢ are in (0,π); the side bound gives `θᵢ ≤ α = 2 asin(1/(2s))`. Write `M = α−2π/3 ≥ 0`. The gaps sum to 2π, so `θᵢ−2π/3 ∈ [−2M,M]`. On this band the gaps stay away from 0 and π (`2π−2α(a) ≤ θᵢ ≤ α(a)<π`), so collisions and contact weights going to zero cannot occur. In cyclic order match P to a regular Q of radius R and rotate Q to the midpoint of the largest and smallest unwrapped phase deviations. The pairwise differences of the three deviations are the three gap deviations up to sign. Thus the maximum absolute angular mismatch Δ is at most `maxᵢ|θᵢ−2π/3|/2 ≤ M` (in fact equality with the first bound for this alignment). At e=0 use P=Q and g=1.

**All distances, not just contacts.** If `g−1 ≥ maxᵢ|gqᵢ−pᵢ|`, then `|x/g−qᵢ| ≤ (|x−pᵢ|+|pᵢ−gqᵢ|)/g ≤ 1`. The old pairs have length at most 1/g, the new Q pairs length exactly 1, and all points have norm ≤ R. With `A = R²−Rs cos Δ`, `D² = (R−s)²+4Rs sin²(Δ/2)`, it suffices for `w = g−1` to satisfy

`(2/3)w² − 2Aw − D² ≥ 0`.                                                   (1)

Indeed `|gqᵢ−pᵢ|² ≤ R²w²+2Aw+D²`; the displayed inequality means this is ≤ w². The exact sufficient factor is `g = 1+(A+√(A²+(2/3)D²))/(2/3)`; coarse constants below avoid trig in the cover. No extrapolation of a partition to incompatible points is used. The pullback can use any endpoint colouring; it need not retain the original contacts or the same quarter assignments.

**Uniform constants.** With `t = √(12r−3) = √(1−12e)`, the chord-half-angle identity gives `sin(M/2) = (1−t)/(4s) = 3e/(s(1+t))`. On the whole band: `R+s ≥ 9/8`, `R/s ≤ 21/20`, `t ≥ 4/5`, `e ≤ 3/100` (all by squaring rational bounds). For Δ ≤ M,

- `D²/e² ≤ 64/81 + 35/3`, since `36R/(s(1+t)²) ≤ 35/3`;
- `A/e ≤ 21/41 + (35/6)e ≤ 21/41+7/40`.

For `Δ ≤ zM`, `0 ≤ z < 1`, use `sin(zM/2) ≤ z tan(M/2)` and `sin(M/2) ≤ 1/11` to get

- `D²/e² ≤ 64/81+12 z²`, since `(35/3)(121/120) < 12`;
- `A/e ≤ 21/41+6 z²e ≤ 21/41+(9/50)z²`.

In (1) these rational bounds give positive slack at `w = Ke` for `(z,K) = (1/4,5/2), (1/2,7/2), (3/4,9/2), (1,11/2)`. Use the sharper full-angle bounds for the last entry. For Hausdorff distance, each old point is displaced by at most `s(g−1) ≤ (11/2)Re`; each added qᵢ is within D of its corresponding pᵢ. Both `(11/2)R` and `√(64/81+35/3)` are < 18/5. The minimum enclosing radius is 1-Lipschitz for Hausdorff distance, proving the claimed lower bound. Finally `(11/2)√e ≤ (11/2)√(3/100) < 1` proves the requested square-root estimate (the linear one is stronger).

**Optimal margins.** For the model with `diam ≤ 1`, the supremum of the optimal 5-colouring diameter at (r,P) lies between the endpoint supremum divided by g and multiplied by g. For the reverse map use `X/g ∪ P` starting from an endpoint X aligned to Q. The analogue of (1) has coefficient `1−r ≥ 2/3` and `A′ = A−e`, same D, so (1) implies it. Also `g=1+Ke ≥ R/s`, since `(R/s−1)/e=1/(s(R+s)) ≤ 160/99 < 5/2`. This reverse assertion uses the table factors, not necessarily the smaller exact root. The all-pairs repair works unchanged for three contacts in higher ambient dimensions and any fixed colour count; it does not supply their endpoint margins.

## 3. Exact residual parameter boxes and the needed margin

**Inputs already available.** Theorem L (chords4/LAYER.md, L1) gives compact splitting at `r ≤ a`, any shape, with a non-explicit uniform margin by compactness; its stated explicit margin `√0.999` stops at `r=0.3038`. M1-T stops at `0.301`; M1 at T=1 reaches `0.302` (remark's variant `0.3024`). U1P (open3b/PLE.md and cert_u1p_row.py, crw1–10) is certified on `[0.301,1/3]` at `F=999/1000`, β=1/4: any two in one closed W-Voronoi cell with at least one exterior point (`|b|≤1/4`) have distance < F. It certifies the frozen exterior and allows any incident cell's colour for the patch. It does **not** certify the patch.

For e>0 put `σᵢ = (α−θᵢ)/(3M)`. These range over the 2-simplex (conversely the gaps are positive and <π on the band). Set `u = max σᵢ`, `v = min σᵢ`; keep the exact feasibility inequalities `v ≤ 1−u−v ≤ u`. Up to cyclic shift and reflection this specifies the gaps. Then `Δ/M = max(3u−1,1−3v)/2`. Use these five closed shape rectangles, intersected with feasibility:

| shape | u | v | z bound | K |
|---|---|---|---|---|
| S1 | [1/3,1/2] | [1/6,1/3] | 1/4 | 5/2 |
| S2 | [1/3,1/2] | [0,1/6] | 1/2 | 7/2 |
| S3 | [1/2,2/3] | [0,1/3] | 1/2 | 7/2 |
| S4 | [2/3,5/6] | [0,1/6] | 3/4 | 9/2 |
| S5 | [5/6,1] | [0,1/12] | 1 | 11/2 |

The strips for u cover [1/3,1]; `u+2v≤1` justifies the narrower upper v bounds in S4–5. Endpoints and ties are included. For a rational hypothesised endpoint bound `0<T₀<1` take `T_cap = max(9999/10000,(1+T₀)/2)` and `bᵢ = max(a,1/3−(T_cap/T₀−1)/Kᵢ)`. Shape Sᵢ at `r ≥ bᵢ` transfers with bound ≤ T_cap. E.g. T₀=0.999 gives all-shape reach `e ≤ 1/6105` at bound 0.9999. Without reserving that slack, the worst-shape linear estimate gives `<1` for `e < 2/10989`. The band has width `437/15000`; covering it by that worst-shape estimate alone would require `T₀ < 30000/34807` (below the known `0.902793` lower bound, R080).

**The list:** for each Sᵢ take `[a,8/25]`, `[8/25,F²/3]`, `[F²/3,1/3]`, cut each upper end at bᵢ and omit if upper ≤ lower. Pair each nonempty interval with Sᵢ. At an omitted equality the point is covered by L or transfer. The cuts record the B1 short-cross witness and the strict triangle-free threshold for G_F; neither cut asserts a patch lemma. At most 15 boxes. Counts predicted before QA: 15 at T₀=.999, 7 at .95, 2 at .903 (the latter two boxes are S4 and S5 in the first strip). At `T₀ ≤ .996`, even the worst-shape cap is strictly below `F²/3`: `.996(1+(11/2)(1/3−F²/3)) < .9999`. Thus all residual F-graphs in that case are triangle-free by ple3's sum-of-squared-distances bound. No numerical classification of shapes.

**Obligation per listed box B:** uniformly for all its admissible finite X, the patch graph with edges `|x−y|≥F` has a list colouring from `S(x)∪{3,4}`, where `S(x)` is the set of incident closed W-Voronoi cells. Equivalently, select patch points using compatible incident cells and leave a bipartite induced graph (one need only check the conflicted points, ple3/NOTES.md §2). U1P makes this a five-colouring of X at F by freezing the exterior and assigning arbitrary exterior ties. Ordinary F-margin certificates not preserving the exterior also suffice. No patch box is asserted certified here.

**Compact bridge.** With the endpoint hypothesis and the listed certificates, all finite admissible sets of the upper band have monochromatic distances ≤ T_cap. Adjoin the chosen contacts to arbitrary finite subsets of a compact input, retaining the radius and allowing diameter ≤1. Then `CruxFin.splits_of_finite_margin` with `η = 1−T_cap > 0` gives splitting; the lower band uses L directly. Therefore `L ∧ endpoint(T₀) ∧ certificates(B) ⇒ Open3`. The new reduction is not Lean-checked; endpoint and patch certificates remain open.

## 4. A finite exact format for each patch certificate (not a sweep)

Take a rational cubic mesh of side h in `[-3/5,3/5]⁴`, `2h < F`. A vertex is `(cube,S)` with nonempty `S ⊆ {0,1,2}`. A subset is feasible if a **single** contact frame in B and a patch representative in each cube exist, with exact incident closed-cell set S for that representative, all in the contact body and pairwise at distance ≤1. Include an edge if the maximum distance between the two cubes is ≥F (rational squared-distance corner test). A certificate supplies a proper list colouring with palette `S∪{3,4}` on each inclusion-maximal feasible vertex subset, with an exact coverage proof for that list of subsets. This is finite; feasibility is real algebraic: the shape bounds use cosines of `2π/3 + kM/4` for integers k, obtainable by half-angle radicals from §2, and gap ordering uses dot products (all gaps in (0,π)). Orient the frame with positive consecutive oriented gaps; any original frame can be reoriented and relabelled. No angular sampling can prune.

Every actual finite patch gives a feasible subset by choosing one representative per occupied vertex. Points sharing a vertex are at distance ≤2h; all other F-far pairs give edges, so the list colouring pulls back. Conversely if the same palette property is proved uniformly at `F′<F` on B, such a finite certificate exists for `4h≤F−F′`: dangerous cell pairs have representative distance ≥ `F−4h≥F′` in every joint witness. This guard-band argument does not assert feasibility or budget for any particular mesh; a failing coarse certificate is not a geometric counterexample.
