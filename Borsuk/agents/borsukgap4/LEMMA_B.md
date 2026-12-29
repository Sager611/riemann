# Below r = 1/3 all conflicts can be moved to one pair of contacts

> **Correction, 29 December 2026.** The reduction below is **not proved**. The step "largest for |z|² = |w|² = ρ" is unjustified for points inside the ball, as in the old proof of [Lemma A](LEMMA_A.md). Nothing published depends on it.

Status: reduction to a planar problem **unproved** (see above); the planar bound is **numerical** (exact vertex evaluation on a grid of contact triangles, ρ = 0.96, 0.975, 0.99, 0.999); not reviewed. Scale √3: ρ = 3r < 1, unit pair = distance √3, κ = 3/2 − ρ, h = √(ρ − 3/4).

**Setting.** Three contacts p₀, p₁, p₂ in the plane W, central angles t₁ = θ₀₁, t₂ = θ₀₂, with p₀ opposite a shortest side. θ_max is the angle of two contacts at distance √3, and ψ = 180° − θ_max/2.
*Then t₁, t₂ ≥ ψ.* Indeed 360° = t₁ + t₂ + θ₁₂, one of t₁, t₂ is ≤ θ_max and θ₁₂ is at most the other, which is therefore ≥ (360° − θ_max)/2. Also ρ cos ψ = −h√ρ.

**Split B(τ, φ).** For −(t₂ − ψ) < τ < t₁ − ψ let f be the unit vector of W at angle 180° + τ from p₀.
- N = {⟨z, f⟩ ≥ h}. A cap of the ball at this height has diameter √3, attained only by antipodal pairs of its boundary circle. Raising the height a little gives diameter < √3. The interior of N contains p₁ and p₂.
- M = {⟨z, f⟩ ≤ h}, divided into four closed quadrants of W^⊥, rotated by φ.

**Reduction.** Let z, w ∈ M lie in one quadrant, with components u, v in W. Then |z − w|² ≤ |z|² + |w|² − 2⟨u, v⟩. As in Lemma A this is largest for |z|² = |w|² = ρ, so |z − w|² ≤ 3 + 2(max(−⟨u, v⟩) − κ) over the planar region
 G = {|u|² ≤ ρ, ⟨u, p_l⟩ ≥ −κ for l = 0, 1, 2, ⟨u, f⟩ ≤ h}.
The form is bilinear, so only extreme points of G matter.

**Planar bound (numerical).** Except for u near p₁ and v near p₂ (polar angles beyond 60° on opposite sides of p₀), max(−⟨u, v⟩) − κ ≤ −0.41(1 − ρ) for τ in the middle half of its range.

So for every r < 1/3 this split leaves only one kind of conflict: a point near p₁ against a point near p₂, both just below the cap, in the same quadrant.

## Local model near p₁ and p₂
For 1 − ρ small put, for z near p₁, z′ = component in W^⊥ and H₁(z) = height above ⟨·, f₀⟩ = h to first order (f₀ for τ = 0); likewise H₂ near p₂. In rescaled units, with T₁ = H₁(p₁), T₂ = H₂(p₂) and T₁ + T₂ > 0:
- compatible: H₁(z) + H₂(w) ≥ −|z′ + w′|²/2, equality for unit pairs;
- z ∈ N iff H₁(z) ≥ τ, w ∈ N iff H₂(w) ≥ −τ (τ rescaled).

**Observation 1.** For two unit pairs (z₁, w₁), (z₂, w₂): (z₁′ − z₂′)·(w₁′ − w₂′) ≤ 0.
**Observation 2.** Let all zᵢ be at distance √3 from p₂ and all wᵢ from p₁. Then zᵢ′·wⱼ′ ≥ T₁ + T₂ for all i, j, with equality for unit pairs. The sectors spanned by zᵢ′, wᵢ′ for unit pairs meet pairwise, so they have a common direction. (If two were disjoint, multiplying the four relations gives sin p · sin q ≤ 0 for two positive angles.)
**Rotation and tilt alone are not enough (exact small examples exist in the local model).** Take w′ = (b, 0) and z′ = (T/b, ±c), with T = T₁ + T₂. The point w has unit partners on both sides, so no boundary of the quadrants separates it from both. A least-squares search also finds families blocking all of a 5 × 6 grid of (τ, φ).

## What this leaves
Recolour points near p₁ and p₂. Useful facts: a planar point near p₁ below p₁'s own height has no unit partner in M at all, so it may take any quadrant. A point z near p₁ with z′ ≠ 0 forces all far points at distance about √3 from p₁ into the half plane y′·z′ ≥ −O(√(1 − ρ)), so p₁ and its neighbours can use a quadrant on the other side, unless points near p₀ block it.
