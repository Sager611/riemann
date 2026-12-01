# Brief p7cert — n = 4, large circumradius: make P7 rigorous

## Setting
- K ⊂ ℝ⁴ is compact with diam K = 1. Its smallest enclosing ball is B(0, √r); Jung gives r ≤ 2/5.
- If r > 3/8 there are 5 affinely independent contacts p_i with |p_i|² = r, weights λ_i > 0, Σλ_i = 1, Σλ_i p_i = 0, and |p_i − p_j| ≤ 1 (ABPR Lemma 2; Chalmers arXiv:2611.17375, eq. (1)).
- Outer body: Ω = B(0, √r) ∩ ⋂_j B(p_j, 1) ⊇ K.
- Contact cells: C_i = {x : |x − p_i| ≤ |x − p_j| ∀ j}, the nearest contact.

**Claim P7(r₀).** For every admissible configuration with r ≥ r₀, every C_i ∩ Ω has diameter < 1. Then every such K splits into 5 parts of smaller diameter.

## Known (rounds/R068.md, R069.md; numerical, multistart SLSQP over contacts, weights and pair jointly; code/p7_adv.py)
- **Worst cell diameter:**

| r | 0.38 | 0.382 | 0.383 | 0.384 | 0.385 | 0.3914 | 0.395 |
|---|---|---|---|---|---|---|---|
| worst | 1.072 | 1.0183 | 1.00002 | 0.9845 | 0.971 | 0.914 | 0.894 |

- **Extremal configuration** (Borsuk/.scratch/p7_adv_*.json):
  - nine unit edges plus one short edge between the two low-weight contacts;
  - x is equidistant from p_1 and two contacts and at distance 1 from the other two; y is symmetric.
- **Power cells** with weights w_i = −1.5 λ_i reach 0.995 at r = 0.38. No contact rule works for r ≤ 3/8, where a weight can tend to 0.
- **Novelty.** A scout found no prior five-part result at large circumradius: ABPR use 7 parts at r ≥ 0.38401; Chalmers uses 5 balls plus a remainder at r ≥ 1957/5000.

## Goal (in order)
1. A rigorous proof of P7(1957/5000), computer-assisted allowed (exact or outward-rounded interval arithmetic, reproducible script).
2. Push r₀ down as far as the margin allows (≥ 0.384; power cells for lower).
3. An exact falsifier below the threshold: an explicit rational or algebraic 7-point diameter-1 set at r ≈ 0.38 with two points at distance exactly 1 in one cell, checked exactly.
4. A short note with statements, method and files; a Lean plan for the main lemma if the proof is computer-assisted.

## Routes (estimate cost first)
- **(a) Certified branch and bound in edge-length coordinates.**
  - Ten edges e_ij; r and λ via Cayley–Menger/barycentric formulas.
  - The Jung identity r = Σ_{i<j} λ_i λ_j e_ij² gives Σ λ_i λ_j (1 − e_ij²) ≤ 2/5 − r, so configurations are near-regular and the admissible region is thin (about 10⁵ boxes, not 10¹⁰).
  - Per box: rigorous embedding enclosures (contact positions within δ_j); an inflated body with balls B(c_j, 1 + δ_j), B(0, √r_max) and cone halfspaces shifted by √r_max(δ_1 + δ_j); cert4 query "D 0 0 1 Rmax maxb".
  - Prune boxes that rigorously violate edges ≤ 1, r ≥ r₀ or λ > 0.
- **(b) Analytic reduction to the extremal family**, then a 1-parameter certified check.
- **(c) t-coordinates.** w = x − p_1, e_j = p_j − p_1, t_j = ⟨w, e_j⟩ ∈ [(|w|² + |e_j|² − 1)/2, |e_j|²/2], Σ_{j≥2} λ_j t_j ≥ |w|²/2, and |w_x − w_y|² = Δtᵀ E⁻¹ Δt with E = Gram(e_2..e_5).
- **Dead:** the dimension-free Gram SDP relaxation gives 2√r (rank 5).

Heavy runs go through Borsuk/.scratch/aws_run.sh.
