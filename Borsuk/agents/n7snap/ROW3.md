# Row 3 at 23/25: one constructive regime and a fan obstruction

Status: exact arguments; fresh review pending. Neither gives (B) on the entire radius window.

## Constructive: thin transverse projection

Let `W` be the three-contact plane, `Π=W⊥`, and `D=diam(proj_Π K)`. Partition the `W`-projection into six anchored sectors of angle `π/3`, then lift their labels to `K` (ties arbitrary). For `w,w'` in one sector with `a=|w|≥b=|w'|`, `|w−w'|²≤a²+b²−ab≤a²≤r`; the zero vector works in any sector. Orthogonality gives six parts of diameters `≤√(r+D²)`. In particular, `D≤5/7` gives cap `919/1000<23/25` since `1/3+25/49<(919/1000)²`. This works directly for compact sets and all row-3 radii (two colours spare). It does not treat the contact star, whose transverse projection has diameter 1.

## Exact blocker: star + any central linear-score fan

For `p₀=(1/√3,0)∈ℝ⊕ℝ⁶`, let `Σ={−p₀/2+(0,u)/2: u∈S⁵}` and `K={p₀}∪Σ`. Include the exact contacts `p₁,p₂` given by `u=±e₁`. Norms squared are `1/3`, all distances in `Σ` are ≤1, and all distances from `p₀` to `Σ` equal 1. The three contacts are unit equilateral, average to 0, and force minimum radius squared `1/3`; two supporting contacts could only force radius `≤1/2`. Thus `K` is a compact admissible row-3 witness. In an 8-colouring at subunit threshold, `p₀` consumes one colour.

**Claim.** Every 7-part partition of `S⁵` by the maximum of seven distinct, homogeneous linear scores has a same-part chord at every threshold below `2√(7/8)`, whatever the orientation, linear shape, or tie rule. Thus such a construction cannot give margin `23/25` on `K`, even if its scores are chosen from `K`. Proof:

1. Subtract the average score. The resulting linear map `L:ℝ⁶→{z∈ℝ⁷:Σ zⱼ=0}` preserves the maximizing index. If singular, perturb antipodal points of its unit kernel by a common small vector where the max is unique; normalization preserves the common winner and their distance tends to 2. Such a perturbation exists because the scores are distinct.
2. Otherwise put `wⱼ=L⁻¹(1−7eⱼ)`, so `Σwⱼ=0`. Take an index `i` of smallest `|wᵢ|`. Split the other six indices uniformly into triples `S,T` and put `x=Σ_{j∈S}wⱼ`, `y=Σ_{j∈T}wⱼ`. Both vectors have index `i` among their maxima and are nonzero, and `x+y=−wᵢ`.
3. Expanding the squared norms, a single index lies in a prescribed triple with probability `1/2`, and a pair with probability `1/5`. Therefore `E(|x|²+|y|²)=(3/5)Σ_{j≠i}|wⱼ|²+(2/5)|wᵢ|²≥4|wᵢ|²`. Pick one split achieving that bound. Then `x·y=(|wᵢ|²−|x|²−|y|²)/2≤−3(|x|²+|y|²)/8≤−3|x||y|/4`.
4. Perturb both by `−εwᵢ` and normalize (length tends to the originals). Then index `i` is the **unique** max and the resulting chord approaches one of length at least `2√(7/8)`. On `Σ`, chords are halved, so a same-colour pair exceeds `23/25` even without ties.

**Regular affine extension.** If the seven score vectors form a regular simplex, adding arbitrary constants merely translates the fan apex to some `a` (solve the six score-difference equations). Let `C_i` be any centered cone containing `−a`. Its strict interior is contained in the corresponding translated cone because all score differences for that label have the same signs under addition. All centered regular cones have the obstruction in step 4 by symmetry; this one retains it. Hence the regular rule fails even with an adaptive translation, independent per-colour score constants, and rotation.

**Scope.** No limit argument or finite surrogate needed: the explicit compact star defeats these rules. This does not exclude general row-3 partitions or witnesses at radius below `1/3`. General irregular affine or nonlinear/adaptive recolouring survives. Suggested NOGO (after review): `ℝ⁷ row 3 at r=1/3: the contact star excludes every central linear-score 7-fan and every affine regular 7-fan on the star (cap ≥√(7/8)), not arbitrary 8-colourings.`
