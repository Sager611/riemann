# Theorem A — diameter graphs with independence number ≤ 2 are (d+1)-colourable

Status: **proved** — reviewer 1 (2026-12-01, ~22:40 UTC): sound, four domain/wording fixes (applied); reviewer 2 (fresh, ~22:46 UTC): COMPLETE, no mathematical gaps (two wording notes, applied). Numerical sanity checks: `code/alpha2_check.py`. Agent `graph`.

## Statement
Let X = (v_1, …, v_N), N ≥ 1, be points of ℝ^d (coincidences allowed; vertices are the indices 1..N) with all distances ≤ 1, and let G be the graph of pairs at
distance exactly 1. If among any three points two are at distance 1 (α(G) ≤ 2), then χ(G) ≤ d + 1, i.e. X splits into
at most d + 1 nonempty parts of diameter < 1. Consequently N ≤ 2d + 2 (sharp: each vertex of a unit regular d-simplex taken twice).

Corollaries.
1. A finite Borsuk counterexample (any dimension) has α ≥ 3 in every (d+2)-chromatic induced sub-configuration: the
   densest "counting" graphs (complements of triangle-free graphs) never give counterexamples.
2. f₃(E^d) = 2d + 2 (3-diametral configurations, Bezdek–Lángi 2022, Remark 2), hence ≤ 2d + 2 points for Polyanskii's
   almost-equidistant diameter sets (his Thm 9: 2d + 4).

Literature (checked 2026-12-01): Corollary 2 was proved independently by Hyunjun Yi, "The 3-diametral number of Euclidean
d-space is 2d+2" (arXiv:2610.40367 = Zenodo 23567485, Oct 2026; same matrix W = 1 − D, trace identity + Perron–Frobenius; also the equality
case and g₃(E^d) ≤ 2d + 1 for distinct points). The colouring statement χ(G) ≤ d + 1 (Borsuk for this class), proved here
via Tutte–Berge and block-wise rank bounds, is not stated in Yi (Zenodo 23567485, 23645265), Bezdek–Lángi
(arXiv:2005.04542) or Polyanskii (arXiv:1708.02039).

## Notation
M := J − D, M_ij = 1 − |v_i − v_j|². So M_ii = 1, M_ij = 0 iff ij ∈ E(G), M_ij ∈ (0, 1] otherwise (diameter ≤ 1 ⇒ M ≥ 0
entrywise). H := complement of G (pairs at distance < 1); α(G) ≤ 2 ⟺ H triangle-free. For Y ⊆ X, M[Y] is the principal
submatrix (= J − D(Y)). W := M − I (zero diagonal, W ≥ 0, supported on E(H)). All facts below are for nonempty Y.

## Facts (each for an arbitrary sub-configuration Y ⊆ X)
- (F1) M[Y] has at most one negative eigenvalue. For x ⊥ 1: xᵀM[Y]x = −xᵀD(Y)x = 2|Σ x_i v_i|² ≥ 0 (D is conditionally
  negative semidefinite); Courant–Fischer.
- (F2) rank M[Y] ≤ d + 2: J − D = (½1 − s)1ᵀ + 1(½1 − s)ᵀ + 2·Gram(v), s_i = |v_i|².
- (F3) If M[Y] ⪰ 0 (Y ≠ ∅) then rank M[Y] ≤ d + 1. Let P = I − J/|Y|: P M[Y] P = 2·Gram(centred Y), rank ≤ d. For x ⊥ 1 with
  P M P x = 0: xᵀMx = xᵀPMPx = 0, so Mx = 0 (M ⪰ 0). Hence dim ker M ≥ |Y| − 1 − d.
- (F4) (Rosenfeld 1991, as in Polyanskii 2019 §3) If M[Y] ⪰ 0 and α(G[Y]) ≤ 2, then |Y| ≤ 2 rank M[Y].
  Proof. W_Y := M[Y] − I: tr W_Y = 0; tr W_Y³ = Σ_{i,j,k} W_ij W_jk W_ki = 0 (repeated indices hit the zero diagonal; three
  distinct indices contain a diametral pair, where W = 0). Eigenvalues of W_Y: −1 with multiplicity m = |Y| − r
  (r = rank M[Y] ≥ 1, as the diagonal of M is 1) and k = r others μ_j > −1. Then Σμ_j = m and Σμ_j³ = m. If m > k, Lemma BL below gives
  Σμ_j³ ≥ m³/k² > m, a contradiction. So m ≤ k and |Y| = m + k ≤ 2r.
- (F5) (Polyanskii 2019, Lemma 2(2) + Perron–Frobenius) If M[Y] has exactly one negative eigenvalue and α(G[Y]) ≤ 2, then
  |Y| ≤ 2(rank M[Y] − 1).
  Proof. U := −W_Y has one eigenvalue λ₀ > 1, the eigenvalue 1 with multiplicity m' = |Y| − r, and k = r − 1 further
  eigenvalues λ_1, …, λ_k < 1 (k ≥ 1, else tr U = λ₀ + m' > 0). Perron–Frobenius for W_Y ≥ 0: its largest eigenvalue
  −λ_min(U) is its spectral radius, so λ₀ + λ_k ≤ 0 with λ_k := λ_min(U). Suppose |Y| ≥ 2k + 1, i.e. m' = k + l, l ≥ 0.
  Put y_i = −λ_i (i < k), y_k = −λ₀ − λ_k ≥ 0; all y_i > −1. tr U = 0 ⇒ Σy = m' = k + l. tr U³ = 0 ⇒
  Σy³ = m' − 3λ₀λ_k(λ₀ + λ_k) ≤ m' (λ₀ > 0 > λ_k, λ₀ + λ_k ≤ 0). Lemma BL: Σy³ ≥ (k + l)³/k² ≥ k + 3l. So
  k + 3l ≤ k + l − 3λ₀λ_k(λ₀+λ_k) ≤ k + l ⇒ l = 0 and equality throughout, forcing all y_i = 1 (equality case of BL)
  and λ₀ + λ_k = 0, i.e. y_k = 0 ≠ 1. Contradiction. So |Y| ≤ 2k = 2(r − 1).
- (BL) (Bezdek–Lángi) If k ≥ 1, x_1..x_k ≥ −2 and Σx_i = k + l with l ≥ 0, then Σx_i³ ≥ (k + l)³/k² ≥ k + 3l, with equality only
  if all x_i = 1 + l/k (equality in the whole chain also needs l = 0). Proof: g = 3x − 2 on [−2, 1], x³ on [1, ∞) is convex
  (slope 3 up to 1, then 3x²), g ≤ x³ ((x−1)²(x+2) ≥ 0), Jensen; at a mean ≥ 1, equality forces all x_i equal to the mean.

## Proof of Theorem A
Because α(G) ≤ 2, every colour class of a proper colouring of G has ≤ 2 points and a 2-point class is an edge of H; so
χ(G) = N − ν(H) (ν = matching number). Tutte–Berge: ν(H) = min_S ½(N + |S| − o(H − S)); for S attaining this minimum,
N − ν(H) = ½(N − |S| + o(H − S)) = Σ_C ⌈|C|/2⌉ over the components C of H − S (Y := X ∖ S ≠ ∅: otherwise ν(H) = N,
but ν(H) ≤ ⌊N/2⌋ < N). Let Y = X ∖ S. Points in different components are not H-adjacent, hence at distance 1, so M[Y] = ⊕_C M[C] is
block diagonal. By (F1) at most one block has a negative eigenvalue.
- Case (i): all blocks PSD. By (F4), rank M[C] ≥ ⌈|C|/2⌉; by (F3), Σ_C rank M[C] = rank M[Y] ≤ d + 1.
- Case (ii): block C₀ has the (unique) negative eigenvalue. By (F5), rank M[C₀] ≥ |C₀|/2 + 1, so ≥ ⌈|C₀|/2⌉ + 1; other
  blocks as in (i); by (F2), rank M[Y] ≤ d + 2.
In both cases χ(G) = N − ν(H) = Σ_C ⌈|C|/2⌉ ≤ d + 1. Finally N ≤ α(G)·χ(G) ≤ 2(d + 1). ∎

**Theorem A′ (same proof, sharper form; lines requested by the audit, Borsuk/agents/simplex8/audit.md §2; fresh reviewer
2026-12-02 ~00:50 UTC: COMPLETE).** Under the
hypotheses of Theorem A, χ(G) ≤ pos(M), the number of positive eigenvalues of M = J − D.
Proof. Case (i): Σ_C ⌈|C|/2⌉ ≤ Σ_C rank M[C] = rank M[Y] = pos M[Y] (M[Y] ⪰ 0). Case (ii): Σ_C ⌈|C|/2⌉ ≤ Σ_C rank M[C] − 1
= rank M[Y] − 1 = pos M[Y] (M[Y] has exactly one negative eigenvalue, by (F1)). Cauchy interlacing (M[Y] is a principal
submatrix) gives pos M[Y] ≤ pos M. Finally pos M ≤ 1 + rank(PMP) ≤ d + 1, where P = I − J/N: M is PSD on 1^⊥ with
PMP = 2·Gram(centred X) of rank ≤ d, and restricting to the hyperplane 1^⊥ lowers pos by at most 1. ∎
Remarks. For X on a sphere of radius ρ ≥ 1/√2 about c in ℝ^d: M = 2ρ²U − (2ρ² − 1)J with U = Gram((x_i − c)/ρ) of rank ≤ d,
so pos M ≤ d and Theorem A′ gives χ ≤ d for such α ≤ 2 sets; for X in a k-flat, pos M ≤ k + 1.

## Remarks
- The diameter condition is essential (W ≥ 0 for Perron in (F5)): unrestricted almost-equidistant sets reach f(2) = 7.
- Polyanskii's Conjecture 16 (≤ ⌊3(d+1)/2⌋ points) fails for d = 2 (regular pentagon, 5 points; also noted by
  Bezdek–Lángi, Thm 9(iv)); Theorem A gives the weaker 2d + 2 in all dimensions.
- The proof uses only: rank/inertia of J − D, tr W³ = 0 (H triangle-free), Perron–Frobenius, Tutte–Berge. For α(G) ≤ 3
  the identity tr W³ = 0 fails; the analogous statement (χ ≤ d + 1 when α ≤ 3) stays open.
- PSD case = spherical case: J − D(X) ⪰ 0 iff X lies on a sphere of radius ≤ 1/√2 (lift: (J − D)/2 is the Gram matrix of
  points on a sphere of radius 1/√2 in ℝ^{d+1}; projecting its centre to their affine hull gives a common centre). The lift
  is Lemma L of node D13/Q6: inner products ≥ 0, orthogonality graph = G. Case (ii) of the proof is the non-spherical case.
