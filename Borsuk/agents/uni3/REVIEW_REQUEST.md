# n=6 row-3 endpoint: two exact barriers for the aligned seven-fan

Exact constructions and proofs below; fresh review pending. No general seven-colour upper bound, Lean check, or Borsuk counterexample is claimed. Arithmetic replay: `UV_OFFLINE=1 uv run --no-project --with numpy python -O Borsuk/agents/uni3/check_fan.py`.

## Rule and claims

Write ℝ⁶ = W² ⊕ Π⁴, R = 1/√3, pᵢ = (R aᵢ, 0), where aᵢ are unit W-vectors at angles 0, 120, 240 degrees. Admissible sets contain the pᵢ, lie in B̄(0,R), and have diameter 1. Their smallest ball is B̄(0,R): the average of the three squared distances from any potential centre z to the pᵢ is R²+|z|². Two contacts cannot support this ball because 2R>1.

Rotate the aᵢ in W by φ to get aᵢ′; choose a unit c∈Π and the four unit regular tetrahedron directions fⱼ in c⊥∩Π. Assign a point (w,b) to a maximizer of the seven scores

    Aᵢ = λ⟨aᵢ′,w⟩ + ⟨c,b⟩,     Bⱼ = −(3/4)⟨c,b⟩ + (3√7/4)⟨fⱼ,b⟩.

λ₀=√(7/2) gives the regular six-simplex: multiply the score vectors by √2/3; their squared norms are 1 and mutual products −1/6 (use aᵢ′·aₖ′=−1/2 and fⱼ·fₗ=−1/3). The phase is modulo 120°, which only permutes labels.

**A. Fixed-phase barrier.** For every prescribed φ there is one admissible compact convex set on which every transverse frame and every λ≥λ₀ gives a part of diameter 1, regardless of ties. For each T<1 there is one finite admissible set defeating those choices at T.

**B. Adaptive-phase barrier for stronger W scoring.** There is one admissible compact convex set with the same conclusion simultaneously for all φ, all transverse frames and all λ≥5/2. For each T<1 one finite admissible set defeats all those choices at T.

## A. Two orbits (lift and phase-shift of the R105 geometry)

Start with centres w=(√3/12,1/4), w′=(7√3/30,−1/10) and transverse radii r=1/2, s=2/5. Write δ=arctan(√3/7), the unsigned W-angle of w′ from a₀. w has W-angle 60°. Normalize φ to [0,60°] by label permutation and, for a negative phase, reflect the construction about a₀. Rotate both orbit centres by β=min(φ,2δ) in W, leaving contacts fixed. Take the closed convex hull of the three contacts and the two complete transverse orbits with those centres and radii.

Both orbits are on the radius-R sphere. On that sphere the contact constraint is aᵢ·w ≥ −R/2. For the first centre |w|=R/2; for the second the absolute W-angle after rotation is at most δ, so the worst possible contact product is the original minimum −R/2 (directly at a₁). Within either orbit distances are at most 2r or 2s. The largest squared cross-orbit distance is |w−w′|²+(r+s)² = 19/100+81/100=1, attained at opposite transverse directions. Taking the closed convex hull preserves all bounds: a difference of convex combinations is a convex combination of generator differences.

In coordinates before rotating the two centres, the target top axis has angle ψ=φ−β in [0,ψₘ], ψₘ=60°−2δ. The first centre differs from it by 60°−ψ (a tie only at ψ=0), the second by ψ+δ≤60°−δ (strict winner among tops). For λ=λ₀ let h=λ₀⟨a,w⟩/r and h′=λ₀⟨a,w′⟩/s, with a at angle ψ. Both h,h′ are positive and <2 by the bounds from |w|, |w′|. Choose a unit d∈c⊥ with fⱼ·d=±1/√3 (normalize f₀+f₁), t=(2/7)(h′−h) and v=t c+√(1−t²)d. The orbit pair x=(w,r v), y=(w′,−s v) (rotate W back by β) has distance 1. For the target top label the score minus the largest bottom score, divided by r or s respectively, is in both cases

    (h+h′)/2 − (√21/4)√(1−t²).

Indeed the normalized transverse advantages are ±(7/4)t and the maximal tetrahedral contribution is (√21/4)√(1−t²). Now h+h′=λ₀(3√3 cos ψ+sin ψ)/4. The parenthesis is positive and concave on [0,ψₘ], so its minimum is at an endpoint. The values are 3√3 and 37√3/13, using (cos ψₘ,sin ψₘ)=(11/13,4√3/13). Both exceed 2√6, so the displayed gap is strictly positive. Increasing λ preserves the two strictly positive gaps since the W products are positive. y is a strict winner and x is at worst tied with another top label. The next section's perturbation removes that tie.

## B. A central sphere and one arc of transverse orbits

Put s=4/9, u=√35/18, θ₀=arccos(3/4), C=cos(60°−θ₀)=(3+√21)/8. Take the closed convex hull of the contacts, the sphere (0,½ S³), and all orbits (w,s S³) with |w|=u and W-angle within θ₀ of a₀. Each arc-orbit point has norm squared 11/36 and each central point 1/4. Arc-to-contact squared distances are at most 23/36+2Ru C<1: C<19/20<13√3/(4√35). Central-to-contact squared distances are 7/12. All central pairs are at distance ≤1. Arc-orbit pairs have squared distance at most (2u sin θ₀)²+(2s)²=47/48. The maximum squared distance between a central and an arc-orbit point is u²+(½+s)²=1. Thus the hull is admissible.

For any φ, choose the top axis nearest a₀ (deviation at most 60°), and w on the arc nearest that axis (deviation at most 60°−θ₀). This top axis is strictly closest to w. Let x=(0,c/2), y=(w,−s c); they are a unit pair. At x all tops beat all bottoms. At y the largest bottom is (3/4)s, beaten by the chosen top since λ⟨aᵢ′,w⟩≥(5/2)uC>(7/4)s. The last inequality is equivalent to 5√35(3+√21)>224; squaring and using √21>32/7 gives 50250>50176. y is a strict winner.

## Tie removal, uniform finite obstruction, limits

In both proofs xε=(1−ε)x+ε y (0<ε<1) is a strict winner of y's label by linearity; |xε−y|=1−ε. This works for every tie-breaking. For each prescribed T<1 choose 0<ε<1−T. At the minimum λ of each family the strict wins and positive W products persist for this fixed pair in an open neighbourhood of its frame (and phase in B). Such frames are compact: O(4), or the W rotation circle × O(4); the tetrahedron is an orthogonal image of one fixed template. A finite subcover gives finitely many pairs. Their union plus contacts is one admissible finite set, and the same pairs keep their labels for every larger λ by positivity of the W products and invariance of the ordering of top scores. No non-seven-colourable diameter graph is implied; the finite set can depend on T.

Scope: A allows the witness to depend on the prescribed phase. B permits a set-dependent phase, but not λ<5/2. In particular a jointly adaptive regular fan, a different fan apex, contact reselection, and general seven-colourings are not excluded. Suggested TREE action: stop searching for a universal fixed W-phase; if testing a W-heavy deformation, do not use λ≥5/2. Reopen only with adaptive phase below that threshold, or a different partition mechanism.
