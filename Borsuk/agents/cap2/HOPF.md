# HOPF.md — the local barrier for ORDERED Lemma-M families, certified (agent a research track, 3 Dec 2026)

Labels: PROVED (paper proof below), CERTIFIED (interval arithmetic, script named), NUMERICAL.
Review: fresh reviewer 2026-12-03 ≈13:10 UTC (review_hopf_1.md): A–C PASS; D PASS WITH FIXES (printed bounds are decimal
displays, rounded below); E PASS WITH FIXES — the barrier is for ORDERED families: M1 applies Lemma M after re-orienting chords,
i.e. it uses Lemma M in every orientation, which the Hopf field violates (chords u and −u: same line, midpoints ±ciu). Fixed below;
M1's own (reversal-closed) class is treated in BARRIER2.md.

## 1. Statement
Fix r ∈ (3/10, 1/3], R = √r. A *Lemma-M chord family* is a set 𝒞 of ordered pairs (x, y) ∈ ℝ⁴ × ℝ⁴ with
  (S) |x|, |y| ≤ R and |x − y| = 1                     (single-chord constraints), and
  (M) |m − m'| ≤ |u − u'|/2 for all (x,y), (x',y') ∈ 𝒞    (Lemma M; u = x − y, m = (x + y)/2).
For a compact X ⊂ B̄(0,R) with diam X ≤ 1 its unit chords form a Lemma-M family (ub, M1.md Lemma M). For a family 𝒞 let
E₁(𝒞) = E_Q #{cells k of the Haar-random central regular-simplex fan QF holding some (x,y) ∈ 𝒞} and call 𝒞 *blocking* if every
fan QF (Q ∈ O(4)) has such a cell.
**Theorem HB (Hopf barrier).** Let H_r = {(c ιu + u/2, c ιu − u/2) : u ∈ S³}, c = √(r − 1/4), ι = left multiplication by the
quaternion i. H_r is a Lemma-M family (all chords have both ends on the sphere |x| = R). Moreover
  (a) CERTIFIED: H_r is blocking at r = 8/25 = 0.32 (every central fan has a cell holding a Hopf chord);
  (b) CERTIFIED: E₁(H_r) ≥ 1.1065 > 1 at r = 31/100 (each of the 5 cells: certified fraction ≥ 0.2212 (display rounded down);
      cell 0 alone suffices: all five Haar cell probabilities agree under the even vertex permutations);
  (c) NUMERICAL: E₁(H_r) ≈ 140·(r − 3/10) for r ≤ 0.308, crossing 1 at r_H ≈ 0.3074 (Monte Carlo, 2,000 rotations, each
      rotation decided exactly by an LP: 0.709 / 0.837 / 0.952 / 1.077 ± 0.022 at r = 0.305 / 0.306 / 0.307 / 0.308);
      blocking already at r = 0.315 on a 40 × 80 quadrature grid.
**Corollary (method barrier, ordered families).** No argument whose only inputs are (S) and (M) for ORDERED chord families proves
UB(1) for r ≥ 0.31, nor PCF (one good rotation) for r ≥ 0.315: it would apply verbatim to H_r (blocking ⇒ every rotation has a bad
cell ⇒ E₁ ≥ 1; the family stays admissible for every larger radius bound).  NOT covered: arguments using (M) in both orientations
of each chord, as ub's M1 does (Lemma C re-orients chords) — see BARRIER2.md (Hopf field on a cap, E₁ crosses 1 at r ≈ 0.317).
Before: the local barrier was stated at r = 1/3 only, with this same (ordered) family (MACHINERY.md §7).

## 2. Proof of the reduction (PROVED)
(i) H_r satisfies (S) and (M): ⟨ιu, u⟩ = 0 and |ιu| = |u| give |x|² = |y|² = c² + 1/4 = r, |x − y| = |u| = 1;
|m(u) − m(v)| = c|u − v| ≤ |u − v|/2 since c ≤ 1/√12 < 1/2.
(ii) Chord directions. With R cos α = 1/2, R sin α = c: x̂ = cos α·u + sin α·ιu = e^{ια}u, ŷ = e^{ι(π−α)}u (unit quaternions
e^{ιθ} = cos θ + sin θ·i acting on the left). So the direction pairs of H_r are exactly the pairs of points at circle-angle
θ_r = π − 2α on the left-i Hopf circles {e^{ιθ}u}; cos θ_r = 1 − 1/(2r), sin θ_r = √(r − 1/4)/r. A fan cell (a cone) holds the chord
iff it holds both directions.
(iii) Rotations. Every Q ∈ SO(4) is v ↦ p v q̄ (p, q unit quaternions); Haar on SO(4) makes p Haar on S³. Q⁻¹ maps e^{ιθ}u to
p̄ e^{ιθ} u q = e^{θ·p̄ip}(p̄uq): it maps the left-i Hopf circles bijectively onto the left-ι′ circles, ι′ = p̄ip, a uniform point
of the 2-sphere of unit imaginary quaternions. Hence cell k of QF holds a Hopf chord iff ι′ ∈ Ω_k, where
  Ω_k = {ι′ ∈ S² : the FIXED cell k holds two points at circle-angle θ_r on one left-ι′ circle},
and P(cell k of QF bad) = area(Ω_k)/(4π), E₁(H_r) = Σ_k area(Ω_k)/(4π), and H_r blocks all of SO(4)·F iff ⋃_k Ω_k = S².
(iv) O(4). The transposition of two simplex vertices is a reflection S with SF = F (cells permuted), so for Q ∉ SO(4) the fan
QF = (QS)F with QS ∈ SO(4), and Q ↦ QS carries Haar measure on the coset to Haar measure on SO(4): the O(4) statements equal the
SO(4) ones.
(v) Certificate form. If w ∈ ℝ⁴ \ {0} satisfies ⟨w, d_j⟩ > 0 and ⟨cos θ_r w + sin θ_r ι′w, d_j⟩ > 0 for the four inward normals
d_j = V_k − V_j of cell k, then ŵ and cos θ_r ŵ + sin θ_r ι′ŵ (both unit, ⟨ŵ, ι′ŵ⟩ = 0) lie in cell k at circle-angle θ_r on the
left-ι′ circle through ŵ, so ι′ ∈ Ω_k. ∎

## 3. Certificate (hopf_cert2.py)
Fan: V_0 = (1,0,0,0), V_k = (−1/4, (√5/4)ε_k), ε ∈ {(1,1,1),(1,−1,−1),(−1,1,−1),(−1,−1,1)} (Gram (5I − J)/4).
ι′-sphere cut into equal-area cells [z₁,z₂] × [φ₁,φ₂] (ι′ = (s cos φ, s sin φ, z), s = √(1−z²)), φ ∈ [0, 710/113] ⊇ [0, 2π].
Per cell: a witness w (rational, from a max-margin LP at the cell centre; children first reuse the parent's w) and the
interval check of (v) for every ι′ in the cell, using ⟨ι′, g⟩ ≥ ⟨ι′_c, g⟩ − |g|·D with D ≥ max|ι′ − ι′_c| enclosed by
|ι′ − ι′_c|² ≤ (s − s_c)² + (z − z_c)² + s_max s_c (φ − φ_c)² (mpmath interval arithmetic, 25 digits); anisotropic bisection.
Runs: `hopf_cert2.py block 8 25 16 32 12` → every leaf certified (12,078 LPs, 51 s): blocking at r = 8/25;
`hopf_cert2.py block 63 200 16 32 14` → every leaf certified (34,380 LPs, 155 s): blocking at r = 63/200 (cert_block_0315.out);
`hopf_cert2.py e1 31 100 48 96 5` → E₁ ≥ 1.1065 at r = 31/100 (cert_e1_031.out; pruned refinement, lower bound only).
Interval soundness reviewed (review_hopf_1.md D): floats only propose witnesses; failures/pruning only lose area.
