# Lemma REG: regular contacts give 5 parts (proved, analytic)

**Lemma REG.** Let p_1, …, p_5 ∈ ℝ⁴ with |p_i − p_j| = 1 for i ≠ j, and let C_i = {x : |x − p_i| ≤ |x − p_j| ∀ j}. Then
diam(C_i ∩ ⋂_j B(p_j, 1)) ≤ √(41/50) < 0.906 for every i. (True value √(3 − √5) = 0.8740, attained at a vertex pair; not needed.)

**Corollary (K5-free).** Every K ⊂ ℝ⁴ with diam K = 1 that contains 5 points at mutual distance 1 splits into 5 parts of diameter ≤ 0.906: K ⊆ ⋂_j B(p_j, 1), and the parts are K ∩ C_i (ties to the smallest index). So the diameter graph of a finite counterexample to Borsuk in ℝ⁴ contains no K₅. No smallest-enclosing-ball argument is needed.

## Proof
Put the circumcentre at 0, so |p_i|² = r = 2/5 and Σ p_i = 0. Fix i = 1 (symmetry). Let e_j = p_j − p_1 (j = 2..5), a basis with Gram matrix E = ½(I + J); let v_j be the dual basis (⟨v_j, e_k⟩ = δ_jk), with Gram matrix M = E⁻¹ = 2(I − J/5).

1. *Coordinates.* For x ∈ ℝ⁴ put a_j = ⟨x, p_1 − p_j⟩. Then x = −Σ a_j v_j, so |x − y|² = (a − b)ᵀM(a − b) for the coordinates a, b of x, y.
2. *Constraints.* |x − p_j|² − |x − p_1|² = 2a_j (as |p_1| = |p_j|), so x ∈ C_1 ⟺ a ≥ 0. Since p_1 = −⅕ Σ_j e_j, ⟨x, p_1⟩ = σ/5 with σ = Σ_j a_j, and |x − p_1|² = aᵀMa − (2/5)σ + 2/5. Hence x ∈ C_1 ∩ ⋂ B(p_j, 1) ⟹ a ≥ 0 and aᵀMa − (2/5)σ + 2/5 + 2 max_j a_j ≤ 1.
3. *Split.* Write a = (σ/4)𝟙 + a_⊥ (a_⊥ ⊥ 𝟙), π = |a_⊥|, μ = max_j (a_⊥)_j ≥ 0. Then aᵀMa = 2π² + σ²/10 and max_j a_j = σ/4 + μ, so step 2 reads 2π² + 2μ + σ²/10 + σ/10 ≤ 3/5. In particular σ ≤ 2.
4. *Spread.* The entries of a_⊥ lie in [−σ/4, μ] (as a ≥ 0) and sum to 0; summing (e + σ/4)(μ − e) ≥ 0 over the entries gives π² ≤ μσ. With step 3: π² ≤ f(σ) := σ(2 − σ)(3 + σ) / (20(1 + σ)) (also for σ = 0, where a = 0).
5. *Diameter.* For d = a − b: dᵀMd = 2|d_⊥|² + (Σd)²/10 ≤ 2(π_a + π_b)² + (σ_a − σ_b)²/10 ≤ h(σ_a) + h(σ_b), with h(σ) = 4f(σ) + (σ − 9/10)²/5 (used (u − v)² ≤ 2(u − c)² + 2(v − c)²).
6. *One variable.* For σ > −1, h(σ) < 41/100 ⟺ 5·(41/100)(1 + σ) − σ(2 − σ)(3 + σ) − (1 + σ)(σ − 9/10)² > 0 ⟺ (9/5)σ² − (74/25)σ + 31/25 > 0, whose discriminant is −104/625 < 0. Hence |x − y|² < 2 · 41/100 = 41/50. ∎

## Check
regular_check.py: exact rational expansion and discriminant; numerical identities of steps 1–2 on 16k random cell points; the extremal vertex pair a = s(1,0,1,0), b = s(0,1,0,1), s = (√5 − 1)/4, gives √(3 − √5) = 0.87403.

## Lean-ready certificate (for agent a research track; identities checked exactly by regular_identities.py, sympy)
Coordinate-free set-up: e_j = v_j − v_1 (j = 2..5) is a basis (Gram G = ½(I + J), det G = 5/16). For x write x − v_1 = Σ c_k e_k and
a_j := (|x − v_j|² − |x − v_1|²)/2 = ½ − ⟨x − v_1, e_j⟩ = ½ − (Gc)_j,   σ := Σ_j a_j.
- (G1) x ∈ C_1 ⟺ a ≥ 0;  |x − v_j| ≤ 1 ⟺ C_j := 3/5 − 2|a|² + (2/5)σ² + (2/5)σ − 2a_j ≥ 0  (uses (G2)).
- (G2) |x − v_1|² = cᵀGc = 2|a|² − (2/5)σ² − (2/5)σ + 2/5  (polynomial identity in c).
- (G3) |x − y|² = (a − b)ᵀM(a − b), M = G⁻¹ = 2(I − J/5)  (b = coordinates of y).
**Point identity** (j any index; use j = argmax a): with Φ(a) = 4|a|² − σ² + (σ − 9/10)²/5,
  2(1 + σ)(41/100 − Φ(a)) = (18/25)(σ − 37/45)² + 52/5625 + 8 Σ_k a_k(a_j − a_k) + 4σ C_j.
  For a ≥ 0 and a_j = max: every term on the right is ≥ 0 and 52/5625 > 0, so Φ(a) < 41/100.
**Pair identity:** Φ(a) + Φ(b) − (a − b)ᵀM(a − b) = 2|a + b − ((σ_a + σ_b)/4)𝟙|² + (σ_a + σ_b − 9/5)²/10 ≥ 0.
Hence |x − y|² < 41/50 for x, y in the same cell. In Lean: nlinarith/linear_combination with exactly these terms.
