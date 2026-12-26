# All but one point: five parts for r < 1/3 when a diameter ends twice on the smallest sphere

Status: **proved**, checked by hand on 25 Dec 2026. Scale by √3: diam X = √3, smallest ball centre 0 and squared radius ρ = 3r < 1. "Unit pair" = distance √3. X ⊂ ℝ⁴ compact, any number of contacts.

**Fact 0.** X contains no equilateral triangle of side √3: the smallest ball of such a triangle has radius 1 > √ρ.

**Lemma A.** Let x*, y* ∈ X be a unit pair with |x*|² = |y*|² = ρ. Let W be the plane spanned by x*, y*, let N be the part of X in the open ball with diameter [x*, y*], and M = X ∖ N. If z, w ∈ M have ⟨z′, w′⟩ ≥ 0 for their components z′, w′ orthogonal to W, and neither is x* or y*, then |z − w| < √3.

*Proof.* Let m = (x* + y*)/2, so |m|² = ρ − 3/4 < 1/4 and ⟨x*, y*⟩ = ρ − 3/2. Let u, v be the components of z, w in W, and s = |z|² ≤ ρ, t = |w|² ≤ ρ. The bounds |z − x*|², |z − y*|² ≤ 3 and ⟨z − x*, z − y*⟩ ≥ 0 read
 ⟨u, x*⟩, ⟨u, y*⟩ ≥ (s + ρ − 3)/2 and ⟨u, x*⟩ + ⟨u, y*⟩ ≤ s + ρ − 3/2,
and the same for v, t. So ⟨v, m⟩ ≤ (t + ρ − 3/2)/2 ≤ |m|². Also |z − w|² ≤ s + t − 2⟨u, v⟩.
With the two slacks in the lower bounds fixed, u moves by m/(2|m|²) per unit of s. So the right side changes at rate 1 − ⟨v, m⟩/|m|² ≥ 0, and likewise in t. It is therefore largest for s = t = ρ. Then u and v lie in the triangle with vertices x*, y* and P, where P is the point of W with |P − x*| = |P − y*| = √3 on the other side of 0. The bilinear form −⟨u, v⟩ is largest at a pair of vertices, with value 3/2 − ρ. This gives |z − w|² ≤ 3.
Equality needs {u, v} to contain x* or y*, or one of them to be P (after the shift to s = ρ) with the other on the segment [x*, y*]. In the first case the point itself is x* or y*, because |x*|² = ρ. The second is impossible: |P| = 3/2 − |m| > 1 > √ρ, and undoing the shift moves the point further from 0. ∎

**Corollary.** X ∖ {y*} is a union of five sets without a unit pair: N ∪ {x*}, and the four parts of M in the closed quadrants of W^⊥. The quadrants may be rotated freely, and x*, y* may be exchanged.

## What is left
1. **The last point.** If no choice works, then for y*, and likewise for x*, the points of X at distance √3 leave no arc of bearings in W^⊥ longer than 90° free. For z at distance √3 from y* and w at distance √3 from x*, compatibility gives ⟨z − x*, w − y*⟩ ≥ 0.
2. **Accumulation.** For infinite X, points of X converging to x* or y* need the same care. Once every single X splits, compactness gives one T < 1 on each closed range of r below 1/3.
3. **No such pair.** X need not have a unit pair with both ends on the sphere. The obvious extension, using the unit pair with the farthest midpoint, is **false**: numerically, for ρ = 0.96 there are ends with squared norms 0.960 and 0.788 and a second unit pair with ⟨z′, w′⟩ ≈ 0.117.
