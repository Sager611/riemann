# Paley(17) in ℝ⁴ (orchestrator top priority, 2026-12-02 from ~05:37 UTC)

P₁₇ = Cay(ℤ₁₇, QR), QR = ±{1, 2, 4, 8}: SRG(17, 8, 3, 4), α = ω = 3, χ = 6, arc-transitive (|Aut| = 136). Any realisation as a
diameter subgraph in ℝ⁴ (unit edges, other pairs ≤ 1, coincident non-adjacent points allowed) is a Borsuk counterexample in ℝ⁴
(the quotient by coincidences is a homomorphic image, so still 6-chromatic).

## Numerical status (prediction P15 in STATUS)
- Penalty Σ_E (s − 1)² + Σ_{non-E} max(s − 1, 0)² (s = squared distance, coincidences allowed), code/p17_real.py: local 955 starts
  and AWS 8 × 1.5 h (random, colour-collapse and vector-colouring starts; ≥ 10⁵ starts per process) all reach the same minimum
  1.4275527893 (all points distinct at the optimum; it is invariant under the automorphism x ↦ 3 − x). P₁₇ − v: 0.73.
- Relaxations (numerical): (a) rank-4 strict vector colouring (unit u_i ∈ ℝ⁴ with ⟨u_i, u_j⟩ ≤ −t on edges; necessary with
  t = 1/4 by Jung, u_i = (x_i − c)/|x_i − c|): feasible for t = 0.12, infeasible for t ≥ 0.15 (penalty 3e−4 at 0.15, 0.38 at 0.25);
  its minimal infeasible core is P₁₇ − v (5-colourable subgraphs are trivially feasible). (b) pos(J − D) ≤ 5 with the P₁₇ pattern in
  ℝ¹⁶ (target K4): infeasible (0.889).
- Averaged 2-point bounds are too weak (feasible at the critical parameters): Gegenbauer/Delsarte LP for (a) with Aut(P₁₇)-averaging
  (code/delsarte_lp.py, degrees ≤ 30) and the Bessel/Schoenberg LP for the realisation (code/bessel_lp.py, Ω₄(r) = 2J₁(r)/r).

## Exact results
- **Lemma P17-noid (certified, code/p17_noid.py).** In any realisation in ℝ⁴ no two vertices coincide. Proof: if x_u = x_w
  (u, w non-adjacent), the 12 vertices of N(u) ∪ N(w) lie on the unit sphere about x_u with distances ≤ 1; by Kupavskii's S³
  theorem the unit graph of their distinct points is (2,2)-sparse, 4-colourable, with pairwise meeting odd cycles. Of the 26,819
  partitions of H₁₂ = P₁₇[N(u) ∪ N(w)] into independent sets (possible further coincidences), only 9 survive (all collapse H₁₂
  onto a unit tetrahedron); their 36 completions by the remaining 3 vertices all violate Λ or Λ′. Aut(P₁₇) is transitive on
  non-adjacent pairs.
- **Reflection reduction (proved, elementary).** Put x₀ = 0; Q₈ = {x_q : q ∈ QR} are unit vectors with ⟨x_q, x_{q′}⟩ = 1/2 on the
  12 edges of the local graph L and ≥ 1/2 otherwise. For w ∈ NQR, ⟨x_w, x_q⟩ = |x_w|²/2 for its 4 neighbours q ∈ T_w = CN(0, w) and
  ≥ |x_w|²/2 for the other 4; so the bisector of 0 and x_w supports conv(Q₈) along T_w at distance |x_w|/2 ≤ 1/2, and x_w = 2y_w
  with y_w the foot of the perpendicular from 0 to aff(T_w) (T_w affinely independent). T₃, T₅, T₆, T₇, T₁₀, T₁₁, T₁₂, T₁₄ =
  {1,2,4,16}, {1,4,9,13}, {2,4,8,15}, {8,9,15,16}, {1,2,8,9}, {2,9,13,15}, {4,8,13,16}, {1,13,15,16} (each a unit path P₄).
  Hence realisations = L-configurations on S³ (a 6-parameter family, 4 branches) satisfying the 16 edges and 12 non-edges among
  the points 2y_w. The sub-problem without these 28 conditions is feasible (penalty 3e−17); with them 0.116 (code/p17_q8.py).
- Earlier exact screens all pass (Λ, Λ′, D+, Theorem A on subsets, V+ with ϑ = √17, SW h = 3, integral primary obstruction 0),
  so an exact exclusion must be global.

## Theorem P (PROVED, computer-assisted: exact certificate, two independent exact verifiers; fresh reviewer 8e83d424 COMPLETE 07:33 UTC; novelty scout beecaf45: not in the literature)
**Statement.** There is no map x : ℤ₁₇ → ℝ⁴ with |x_a − x_b| = 1 whenever b − a ∈ ±{1, 2, 4, 8} and |x_a − x_b| ≤ 1 otherwise.
So P₁₇ is not a diameter subgraph in ℝ⁴, even with coincident points; in particular no set of diameter 1 in ℝ⁴ has a
diameter graph containing P₁₇, and P₁₇ (the only circulant counting candidate in ℝ⁴ inside the Theorem W window) is excluded.

**Proof (degree-4 Positivstellensatz certificate = O(4)-symmetrised level-2 Lasserre dual).** Translate so x₀ = 0; let
X ∈ ℝ^{16×4} have rows x₁, …, x₁₆ and G = XXᵀ. The 68 edge equations are linear in G (|x_a − x_b|² = G_aa + G_bb − 2G_ab,
|x_b|² = G_bb), of rank 68 on the 136 entries; so G = G(φ) = G₀ + Σ_{t=1}^{68} φ_t G_t with exact rational G_t (rref).
For a realisation the following are ≥ 0:
- σ_T := tr(TGTG) − tr(TG)²/4 = ‖XᵀTX‖²_F − ⟨XᵀTX, I₄⟩²/4 (T symmetric; Cauchy–Schwarz, ‖I₄‖² = 4 — the only place where
  the dimension 4 enters);
- α_A := −tr(AGAG) = ‖XᵀAX‖²_F (A antisymmetric);
- for each of the 68 non-edges f = {a, b}: 1 − D_f ≥ 0 and (1 − D_f)·vᵀGv ≥ 0 (D_f = |x_a − x_b|², G ⪰ 0).
The certificate (out/p17_cert_R4.json, 159 kB, integers) gives positive rationals and rational T_k (33 terms), A_k (36 terms),
v-vectors for the non-edges (204 terms), λ_f ≥ 0 and κ = 7/2000 such that
Φ := Σ μ_k σ_{T_k} + Σ ν_k α_{A_k} + Σ_f [λ_f (1 − D_f) + (1 − D_f) Σ_j ρ_{fj} v_{fj}ᵀ G v_{fj}],
a quadratic polynomial in φ, equals φ̃ᵀ M φ̃ (φ̃ = (1, φ)) with −M − κ E₀₀ ⪰ 0 (exact LDLᵀ, all pivots ≥ 0). Hence
Φ ≤ −κ < 0 on the whole affine space of solutions of the edge equations, while Φ ≥ 0 at every realisation. ∎

**Verification.** Two independent exact programs: code/p17_round.py (index formulas, dense exact blocks; builds the
certificate from the SDP dual of code/p17_dual.py) and code/p17_verify.py (trace formulas from low-rank terms, own
check that φ ↦ G(φ) parametrises all solutions of the edge equations: ranks 68 + 68 = 136, own LDLᵀ; self-test of the trace
formulas against index and tensor formulas on random integer data); both print CERTIFIED (out/p17_verify_R4.log, 43 s).
Controls of the pipeline: certifies K₅ in ℝ³ and Cay(ℤ₇, ±{1,2}) in ℝ² (true by Theorem A); cannot certify (relaxation
feasible) K₅ in ℝ⁴, the pentagram in ℝ², the heptagram in ℝ², Cay(ℤ₇, ±{1,2}) in ℝ³, Cay(ℤ₉, ±{1,2,4}) in ℝ³, and P₁₇ in ℝ⁵
(primal slack 1.7e−9). Primal (code/p17_las2.py): P₁₇ in ℝ⁴ min slack 0.0298 > 0.

**Method (new tool for the graph node).** For any graph H and dimension d: Gram-parametrise the edge equations, then search
Φ = Σ σ_T + Σ α_A + Σ_f (1 − D_f)(λ_f + ⟨Z_f, G⟩) with −M ⪰ κ E₀₀ — an SDP of size ≈ (#Gram entries)²; exact rounding is
easy because the margin is interior (Z_W ⪰ 10⁻⁴ I). It captures coincidences (no distinctness assumption) and is global
(not a link/local condition): P₁₇ passes all local, spectral and SW screens.

**Review.** Fresh reviewer 8e83d424 (statement, proof and full verifier source inline; it re-ran the verifier): COMPLETE —
nonnegativity of every summand (Cauchy–Schwarz with ‖I₄‖² = 4; antisymmetric term; non-edge terms), completeness of the
parametrisation (A g₀ = 1, AB = 0, rank A = rank B = 68 of 136 ⇒ im B = ker A), correct reconstruction of M (scalings,
homogenisation), correct exact LDLᵀ PSD test, exact arithmetic only (Fraction / Python int), no injectivity assumption.
**Novelty.** Scout beecaf45: Kupavskii (arXiv:1306.3910, χ ≤ 4 only on spheres of radius > 1/√2), Kupavskii–Polyanskii
(arXiv:1402.3694), Bulankina–Kupavskii–Polyanskii (Math. Notes 2015), Swanepoel (arXiv:0707.0213) contain no P₁₇ obstruction;
no SOS/Lasserre non-realisability certificate for a specific unit-distance or diameter graph found; arXiv math.CO/math.MG
2026-11/12 listings: nothing relevant.

**Numerics (final).** AWS: 8 processes × 1.5 h, 3,927,934 starts (random, colour-collapse, vector-colouring lift): every run's
best penalty is 1.4275527893 (P15 confirmed).
