# Lemma ΣΣ — two Σ-spheres share at most one sphere's worth of chords (cex4)

Setting (r = 1/3): R² = 1/3; for a unit vector c let Σ(c) = {y_c(e) = R(c/2 + (√3/2)e) : e ⊥ c, |e| = 1}, a 2-sphere on S(0, R)
(points at angle 60° from c). Its diametral chords are {y_c(e), y_c(−e)} (|y_c(e) − y_c(−e)| = R√3 = 1); call e (up to sign) the
chord direction. On S(0, R): |x − y|² = (2/3)(1 − ⟨x̂, ŷ⟩), so |x − y| > 1 ⟺ ⟨x̂, ŷ⟩ < −1/2.

**Lemma ΣΣ.** Let c₁, c₂ be unit vectors at angle δ with 0 < δ < 120°, and let ρ be the rotation by δ in the plane span(c₁, c₂)
taking c₁ to c₂, the identity on its orthogonal complement. Then for every unit e ⊥ c₁ the chord {y_{c₁}(±e)} and the chord
{y_{c₂}(±ρe)} contain two points at distance > 1. (ρ maps c₁^⊥ onto c₂^⊥ and commutes with e ↦ −e.)

**Proof.** Coordinates: c₁ = (1,0,0,0), c₂ = (cos δ, sin δ, 0, 0), e = (0, a, b, c), a² + b² + c² = 1; then ρe = (−a sin δ, a cos δ, b, c).
For signs s₁, s₂ ∈ {±1} put ŷ₁ = c₁/2 + (√3/2)s₁e, ŷ₂ = c₂/2 + (√3/2)s₂ρe (unit vectors). With ⟨c₁,c₂⟩ = cos δ, ⟨c₁, ρe⟩ = −a sin δ,
⟨e, c₂⟩ = a sin δ, ⟨e, ρe⟩ = 1 − a²(1 − cos δ):
  ⟨ŷ₁, ŷ₂⟩ = ¼cos δ + (√3/4)(s₁ a sin δ − s₂ a sin δ) + ¾ s₁s₂ (1 − a²(1 − cos δ)).
Take s₁s₂ = −1 with s₁ = −sign(a) (any choice if a = 0): ⟨ŷ₁, ŷ₂⟩ = ¼cos δ − (√3/2)|a| sin δ − ¾ + ¾a²(1 − cos δ).
This is < −1/2 ⟺ (1 − cos δ)(¾a² − ¼) < (√3/2)|a| sin δ ⟺ (dividing by 2 sin(δ/2) > 0) sin(δ/2)(¾a² − ¼) < (√3/2)|a| cos(δ/2).
- a = 0: left side −¼ sin(δ/2) < 0 = right side.
- 0 < |a| ≤ 1/√3: left side ≤ 0 < right side.
- |a| > 1/√3: equivalent to tan(δ/2) < g(|a|) := 2√3|a|/(3a² − 1); g is decreasing on (1/√3, 1] (g' ∝ −(3a² + 1) < 0), g(1) = √3,
  and tan(δ/2) < √3 since δ < 120°.
So ⟨ŷ₁, ŷ₂⟩ < −1/2, i.e. |y₁ − y₂| > 1. ∎

**Corollary (capacity of two Σ-pieces).** Let 0 < δ < 120°. If a set Y of diameter ≤ 1 contains the chords of Σ(c₁) with directions in
A₁ and those of Σ(c₂) with directions in A₂ (A_i ⊂ unit sphere of c_i^⊥, symmetric), then so does its closure (diameter ≤ 1) for the
closures Ā_i (continuity of e ↦ y_c(e)); the lemma gives ρ(Ā₁) ∩ Ā₂ = ∅, and ρ is an isometry c₁^⊥ → c₂^⊥, so for the normalised
rotation-invariant measures σ_i: σ₁(Ā₁) + σ₂(Ā₂) ≤ 1, hence σ₁*(A₁) + σ₂*(A₂) ≤ 1 for outer measures. Two Σ-spheres with distinct
centres less than 120° apart carry together at most one sphere's worth of chords (two_sigma.py: the conflict graph has a perfect
matching). (δ = 0 is excluded: Σ(c₁) = Σ(c₂) carries two full direction sets.)

Review (fresh reviewer, 2026-12-02 ≈21:45 UTC): lemma — algebra, signs, cases and monotonicity correct; corollary — measurability and
δ > 0 gaps, repaired above exactly as the reviewer prescribed (closures / outer measures; δ > 0). Status: PROVED.
