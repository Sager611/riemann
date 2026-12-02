# MACHINERY.md — union-bound tools and the M2 analysis (agent ub)

Labels: PROVED / NUMERICAL / CONJECTURE. Notation: M1.md (cells C_k, Q Haar, E_T, s₀ = √(1/20), R² = r).

## 1. Proved tools (reusable)
- **Lemma M** (M1.md): diametral chords (x,y), (x',y') of a diameter-1 set: |m − m'| ≤ |u − u'|/2 (m midpoint, u = x − y);
  for chords of length ≥ T: |m − m'|² ≤ 1 − T² + |u − u'|²/4. Only pairwise compatibility is used.
- **Cell lemma** (M1.md Lemma C.2): a chord of length ℓ inside one closed cell has midpoint |m| ≥ ℓ/√20; with |x|,|y| ≤ R:
  |m|² + |⟨m,u⟩| ≤ R² − ℓ²/4. At r = 1/3 capturable unit chords have |m| ∈ [0.2236, 0.2887], radii ≥ ρ₀ = 0.5178.
- **Slack identity** (Lemma C.1): 4|m|² − ℓ²/5 = |p°|² + s·t + (4/5)q̄²; capture region of one cell = Lemma-C neighbourhood
  of the 3 rigid chords (m₀, d_σ) of size ω ≈ √(5δ), τ ≈ √(5δ)/2 (sharp: SLSQP attains it).
- **Lemma K** (conditioning on d* = Qd_σ): P(pairing σ captures) ≤ g((τ̂ + √(3/8)Δ)/s₀), Δ = √(1 − T² + ω̂²), whatever
  X's chord family is. ⇒ Theorems M1, M1-T.
- **Lemma S (120° normalisation).** A cell is a convex cone, so if it contains directions x̂, ŷ at angle θ ≥ 120° it contains
  the whole arc between them, in particular the symmetric 120° sub-pair. Hence for r ≤ 1/3 (all capturable chords have
  θ ≥ 120°): E_1(X) ≤ E[#cells containing a pair of F′(X)], F′(X) = symmetric 120° sub-pairs of X's capturable chords.
  (F′ loses compatibility: its endpoints may be > 120° apart.)
- **Wedge form of capture (spherical 120° pairs).** For a, b ∈ S³ at 120°, write a = (√3/2)z − e/2, b = −(√3/2)z − e/2
  (z ⊥ e unit; z = chord direction, −e/2 = midpoint direction scaled). The cell with facet normals n₁..n₄ (pairwise 60°,
  37.76° from the axis) captures (a,b) ⟺ ⟨n_j, −e⟩ ≥ √3|⟨n_j, z⟩| ∀j ⟺ all four facet normals lie in the 60°-wedge
  W(z,e) = {n : projection of n onto span(z,e) within 30° of −e}. (Check: ⟨a, n⟩, ⟨b, n⟩ ≥ 0 ⟺ ⟨−e,n⟩ ≥ √3|⟨z,n⟩|.)

## 2. Structure at the crux r = 1/3 (spherical part) — PROVED unless marked
- Y = X ∩ S(0,R) has angular diameter ≤ 120°; diametral pairs (a,b) = closest pairs (a, c = −b) of Y and −Y, at 60°.
  Their geodesic midpoints z form the medial set H (= chord directions u), with normal e(z) (midpoint m = −(R/2)e(z)).
- H avoids the open 30°-balls around a and around c for every closest pair: two-sided 30°-ball condition, so H has no
  interior, is locally a Lipschitz graph with |curvature| ≤ cot 30° = √3, and area(H) ≤ 2π²/(2∫₀^{π/12}(sin(π/12 − t)/sin(π/12))²dt)
  ≈ 69 (normal segments of length < 30° are disjoint; volume count, heuristic constant).
- Contact star X₀ = {p₀} ∪ Σ₀ (Σ₀ = 120°-sphere of p̂₀): H = S(±p̂₀, 30°) (star, curvature √3, extreme) ∪ p₀^⊥ (Σ₀'s
  antipodal pairs, curvature 0, the other extreme). Full closed sphere components occur only at these two extremes
  (a sphere S(c,ρ), 30° < ρ < 90°, would need Y ⊇ S(c, 150° − ρ) of diameter > 120°).
- NUMERICAL: E(star part) = q*(120°) = 0.2025, E(Σ part) = 0.2027 ± 0.003, E₁(X₀) = 0.405 (cex4 star_exact.py, 40,000 fans).

## 3. Why local union bounds cannot give M2 (quantitative barrier for this method class)
- Lemma K at r = 1/3: even for the single Σ₀ family (all chords share one midpoint, Δ = 0) the capture region's midpoint extent
  alone gives 15·g(τ/s) ≈ 2.1 (truth 0.2027); with the direction spread it saturates.
- Covering the capture region by Lemma-K pieces of size h costs ≈ 0.008/h³ per cell (piece cost ∝ h², piece volume ∝ h⁵ in
  the 5-dim space of 120° chords): no h works.
- Fubini/Markov (E[captured 3-volume] = ∫ p₁) fails at barely captured fans; best trade-off over the enlargement ε ≈ 470×.
- Kac–Rice/Morse counts of the deepest captured chord need derivatives of curvature (unbounded for general X); only
  vertex-type critical points (2 active constraints on a 2-dim H, 3 on a 3-dim family) have bounded densities.
  Conclusion: a proof of M2 must use global structure (how many independent stars/Σ-spheres a diameter-1 set holds),
  not pairwise Lipschitz control alone. The pairwise information (Lemma M) is exactly what Lemma K exploits.

## 4. Adversarial data (NUMERICAL)
- open3b ubfree_r0.3333_T0.999_s91 (702 pts): E_0.999 ≈ 0.27 (2,000 fans); cells with a captured pair of type
  both-on-sphere 0.13, one interior 0.23, both interior 0.14; top hubs are interior points at radius 0.5645–0.5650 with
  97–130 partners each (partial stars with fat partner caps, min angle ≈ 122°); contacts (0.57735) hit most often.
- Lenz arcs (two orthogonal concentric arcs, complete bipartite diameter graph, r(β) = 1/2 − cos²(β/2)/4): E₁ ≈ 0.0003
  (r = 0.3125), 0.016 (1/3), 0.069 (0.353), 0.17 (3/8). Weak: both arcs must meet one cell's far region.
- Lemma C is sharp (mc_lemmaC.py).

## 5. CONJECTURE (capacity form of UB at r = 1/3)
Every compact X ⊂ B̄(0, 1/√3) with diam X ≤ 1 has E₁(X) ≤ 2q*(120°) + o(1) ≈ 0.41: a diameter-1 set holds at most one
full star and one full Σ-sphere (two full stars or two full Σ-spheres are incompatible: max distance between points of
two distinct Σ-spheres is √(|m₁ − m₂|² + 1) > 1), and partial structures trade off. A proof needs an inequality
E ≤ Σ_structures (capture capacity), capacity(star) = q*(γ_hub), capacity(Σ) ≈ q*(120°), plus a compatibility
inequality on the structures. Open.

## 6. Axis-profile formulation (PROVED identity; route for M2)
Write Q = (axis a = Qv_0, rotation g ∈ O(3) about a). Then P(C_0(Q) bad) = (1/2π²) ∫_{S³} π_X(a) da with
π_X(a) := μ_{O(3)}{g : the cell (a, g) captures a chord of X}, so E_1(X) = (5/2π²) ∫ π_X(a) da and UB(1) ⟺ ∫ π_X < 2π²/5 = 3.95.
Spherical 120° chords (z, e) (wedge form, §1): the facet normals are n_j = cos β·a + sin β·g t_j (β = 37.76°, t_j a regular
tetrahedron in a^⊥; cos²β = 5/8). Summing the four wedge inequalities gives the necessary conditions ⟨a, −e⟩ ≥ √3|⟨a, z⟩| and
⟨a, −e⟩² ≥ 1/2 + 3⟨a,z⟩² (axis within 45° of the midpoint direction −e). For −e = a exactly the condition is
|⟨g t_j, z⟩| ≤ cot β/√3 = 0.7454 ∀j, i.e. g⁻¹z ∈ Ω := 6 caps (≈13°) around the octahedral directions of the tetrahedron.
Hence π_X(a) ≈ P_g(gΩ ∩ Ẑ_a ≠ ∅), Ẑ_a = directions (in a^⊥) of X's chords whose midpoint direction is ≈ a ("fibre").
- Σ₀: fibre = whole S² on a ≈34° cap of axes around −p̂₀ (π ≡ 1 there): ∫π = 0.80 → E = 0.2027.
- star at p₀: fibres are small caps over the 2-sphere S(p̂₀, 60°) of axes (π ≈ 0.16 on a shell of volume ≈ 5): ∫π = 0.80.
- generic 3-dim families: point fibres (π ≈ 6·area(cap)/4π ≈ 0.08–0.15) over a 3-dim set of axes: ∫π ≲ 0.15·2π² ≈ 3.
MISSING GLOBAL LEMMA (would give M2 with the factor-2.47 room): ∫_{S³} min(1, c·N_a) da < 3.95 for every admissible X,
N_a = covering number of the fibre Ẑ_a at the patch scale. Fat fibres need nearly full Σ-spheres (a direction set missing
a cap of radius < 32° meets every rotated Ω), and two nearly full Σ-spheres are incompatible; quantifying the trade-off
between fat fibres, star shells and point fibres is the open step.

## 7. Barrier for Lemma-M methods: the Hopf chord field (PROVED construction + NUMERICAL E)
- Field: u ∈ S³ (unit quaternions), m(u) = (R/2)·iu (left multiplication by i, a unit tangent Killing field), chords
  x, y = m(u) ± u/2, R² = 1/3. Every chord has length 1 and both endpoints on S(0,R) (|m|² + 1/4 = 1/3, m ⊥ u); Lemma M holds
  (|m(u) − m(v)| = (R/2)|u − v| ≤ |u − v|/2); every single-chord constraint of a capturable chord holds.
- hopf_E.py (20,000 chords, 1,000 Haar fans): E₁ ≥ 4.98 — almost every cell of every fan captures a chord.
- So Lemma M plus single-chord constraints cannot give UB(1) at r = 1/3 (Lemma K, the fibre/Fubini count of §6 and any
  argument using only the summed parallelogram inequality are barred). The field is not admissible: cross distances reach
  √(4/3) (|x_u − y_v|² = 2/3 + ⟨u,v⟩/3 + R⟨iu, v⟩).
- **Lemma G (what the field violates; PROVED, one line).** For diametral chords of a diameter-1 set:
  |⟨m_u − m_v, u + v⟩| ≤ |u − v|²/4 − |m_u − m_v|² (from |x_u − y_v| ≤ 1 and |x_v − y_u| ≤ 1 separately; Lemma M is
  the consequence RHS ≥ 0). Midpoint differences are tangential to second order; for differentiable families
  ⟨Dm(u)[w], u⟩ = 0 (w ⊥ u), i.e. m = φu + ∇_Sφ with φ = ⟨m,u⟩ odd (for a constant-width completion: the odd part of the
  support function). The Hopf field is divergence-free, not a gradient, and fails Lemma G at first order.
- Consequence for M2: a proof must use the gradient structure (Lemma G / full four-distance compatibility). The extremal
  structures are eikonal-type gradients: star ↔ distance to a point, Σ ↔ distance to a great sphere.
