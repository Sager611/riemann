# All but one point: five parts for r < 1/3 when a diameter ends twice on the smallest sphere

> **Correction, 29 December 2026.** The version of 26 December was marked as proved after a check by its author only. [An independent review](review/R1_2026-12-29.md) found a false step in that proof and a missing case. The lemma is true as stated below. Its proof is now [the direct argument in the package on free balls](../borsuklens4/PROOF.md), which is reviewed and more general. No other published result used the faulty step.

Scale by √3: diam X = √3, smallest ball centre 0 and squared radius ρ = 3r < 1. X ⊂ ℝ⁴ compact, any number of contacts.

**Fact 0.** X contains no equilateral triangle of side √3: the smallest ball of such a triangle has radius 1 > √ρ.

**Lemma A.** Let x*, y* ∈ X be at distance √3 with |x*|² = |y*|² = ρ > 3/4. Let W be the plane spanned by x*, y*, let N be the part of X in the open ball with diameter [x*, y*], and M = X ∖ N. If z, w ∈ M have ⟨z′, w′⟩ ≥ 0 for their components orthogonal to W, and neither is x* or y*, then |z − w| < √3.

**Case ρ = 3/4.** Then x* = −y*, and W is only a line. X lies in the ball with diameter [x*, y*], and the five cones of a regular simplex around the centre split it.

**Corollary (ρ > 3/4).** X ∖ {y*} is covered by five sets without a pair at distance √3: N ∪ {x*}, and the parts of M ∖ {x*, y*} in the closed quadrants of W^⊥. For infinite X this does not yet give diameters below √3.

**What was wrong.** The old proof moved both points to the sphere and claimed that their projections then lie in the triangle x*, y*, P with |P − x*| = |P − y*| = √3. The two lower bounds meet in a different point, (ρ − 3/2)m/|m|² with m = (x* + y*)/2, so the triangle can miss admissible points.

## What is left
The last point cannot always be placed: [13 points defeat every choice](../borsuklens4/PROOF.md), and there are smooth sets with three contacts in which no diameter lies on the boundary of a ball of radius below 1 that contains the set. So this lemma alone does not settle r < 1/3.
