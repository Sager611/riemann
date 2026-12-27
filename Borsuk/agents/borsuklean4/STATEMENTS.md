# Statement comparison for [Terms.lean](Terms.lean)

## Compact

- [Route6](../lean6/Route6.lean) lines 31, 40, 46–47, 885–887: same E, Splits, IsMinBall, ContactRep, in namespace Three. The argument order in Endpoint is that of Open3 (898–899), with both radius inequalities replaced by equality to 1/3. No hypothesis excluding extra contacts. ContactRep requires an affinely independent triple with strictly positive barycentric weights, not uniqueness of the representation.
- [CLOSED](../borsukhalf4/CLOSED.md), theorem and corollary: diameter 1 rather than √3, no coordinate normalisation assumed. UniformEndpoint puts T outside all compact sets and all choices of their balls and contacts. It bounds the diameters of the five intersections by ≤ T, not pointwise strict inequalities. As in Splits, classes can overlap or be empty: take the first containing class for disjoint parts. The implication to Endpoint is in Terms. No explicit T, no band below the endpoint and no claim for arbitrary noncompact inputs in this statement.
- [FiniteMargin](../crux3/lean/FiniteMargin.lean) lines 45–51 instead asks for a common positive η over finite sets on the whole interval. This is not the finite statement (C).

## Finite

[REDUCTION](../borsukhalf4/REDUCTION.md), §§1–2. C concerns absence of a path, not a margin. The following changes strengthen the input generality or change only notation.

1. Quantify over finite sets of coordinate records (aᵢ,aⱼ,aₖ,δ,b), with the three slots in the order of the arbitrary distinct i,j,k. No fixed frame, chosen contact indices, or explicit W component. No requirement that contacts belong to the set; only the coordinate identities and inequalities they imply are needed.
2. Pt.good states nonnegativity, depth ≤ 1, the sum identity, and (N) on the diagonal. Pair compatibility is nonnegative slack (N), equality means a unit pair. In the geometric model aₗ = 1 − |x−pₗ|²/3, hence Pt.reg (each coordinate < 1) means not a contact.
3. A phase is a unit vector s, with coordinates in its frame given by s.dot, s.det. The closed quadrants encode A₄, A₁, A₂ in order. No extra b ≠ 0 in Path: both unit edges through a regular point of Tᵢ force strict negativity of transverse inner products by the positive right sides of Lemma 3. Thus zero transverse vectors do not yield paths. No distinctness condition is added.

## OSI

[REDUCTION](../borsukhalf4/REDUCTION.md), §§4–5; [CLOSED](../borsukhalf4/CLOSED.md), last paragraph.

- Cartesian t.P = (x,y) instead of (λ,ν); the change of basis is orthogonal. d = (cos β,−sin β), so λ = d·P − d.x, ν = det(d,P) + d.y and sin β + ν = det(d,P). S has the three common weak inequalities, then exactly the normal or sub alternatives, including their overlap. Ms takes r² as input.
- Fin (n+1) starts at 0. Unit directions in the open lower half-plane, strictly positive det(later,earlier) and final negative first coordinate give exactly 0 < β₁ < … < β_J < 180 and β_J > 90. No mesh bound is part of OSI.
- F, A, B have no sign changes except writing yₜx_c ≤ xₜy_c as det(t,c) ≥ 0 (and conversely in B). d is later, e earlier. A's conditional clause retains both antecedents. For α, vanishing denominator for t takes precedence (including two infinities); only c infinite gives zero. Otherwise the three finite branches are literal.
- Row.OSI is the contrapositive exclusion as a strict λ bound under the earlier-index alternatives; the existential c stays inside each earlier index. Last L has the weak upper bound −cos β_J. OSI quantifies over the **closed** interval [1,3/2], stronger than Theorem 9's half-open hypothesis and required for the compact limit. No λ,ν box restrictions.

## Plug-in

[RouteSignature](RouteSignature.lean) contains the five verbatim declarations used by [Plug](Plug.lean); replay compares them to the source by line. This isolates the interface from unrelated deprecated syntax in the full legacy file (stdSimplex, isCompact_stdSimplex, push_neg, Set.mem_setOf_eq). To integrate with an existing build of Route6, replace the RouteSignature import in Plug by Route6, not both. The new theorem open3_of_below takes exactly the same hypotheses as Open3 except that the upper bound in its argument is strict.
