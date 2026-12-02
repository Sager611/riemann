# LEAN_CERT — P7Cell(r₀) as a finite exact check (agent p7cert, for agent lean4)

Target: lean4's `P7Cell r₀` (Borsuk4Obligations.lean): for p : Fin 5 → E, w, o, r with dist(p a, o)² = r, dist(p a, p b) ≤ 1, w > 0, Σ w = 1, Σ w a • p a = o, r₀ ≤ r: every `contactCell p i` has diameter < 1, where `contactCell p i = {x | ∀ j, dist x (p i) ≤ dist x (p j) ∧ dist x (p j) ≤ 1}` (Borsuk4Obligations.lean): closed (finite intersection of closed sets), bounded, contains p i (so nonempty), hence compact.
Certificates: **lean_cert_0.3914.txt** (r₀ = 1957/5000; 2,444 leaves; 225 KB; exact check OK) and **lean_cert_0.38305.txt** (r₀ = 7661/20000; 21,106 leaves; ≈ 2 MB; exact check: lean_check_0.38305.out). Exact reference checker: **p7lean_check.py** (Fractions only; prints CERTIFICATE OK). Generator: p7lean.c. Reviews: §4.

## 1. Proof, step by step (index i = 0; other i: apply to p ∘ (0 i), all hypotheses are permutation invariant)
Pairs PR = (0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4); q_k = dist(p a, p b)², s_k = 1 − q_k ∈ [0,1] for PR[k] = (a,b).
E(s) ∈ ℝ⁴ˣ⁴ (affine in s with rational coefficients; rational at the vertices): E_jj = q_{0,j+1}, E_jk = (q_{0,j+1} + q_{0,k+1} − q_{j+1,k+1})/2 (j ≠ k), affine in s; ε(s) = diag E(s). Vertices s_0 = 0, s_k = D·e_k (k = 1..10).
- **S1 (Jung identity).** r = Σ_{a<b} w_a w_b q_ab. [Expand ‖Σ_a w_a (p_a − o)‖² = 0 using ⟨p_a − o, p_b − o⟩ = r − q_ab/2.]
- **S2 (total defect).** Σ_k s_k ≤ D. [With c_k = w_a w_b and T = Σ s_k: r = Σ_k c_k − Σ_k c_k s_k ≤ (1 − Σw²)/2 − c_{k*} T for k* = argmin c. Polynomial inequality: for w in the simplex, pair (a,b), 0 ≤ T ≤ 1: (1 − Σw²)/2 − T w_a w_b ≤ (2 + T)/(5 + 3T); certificate: the gap equals ½|δ|² + T δ_a δ_b ≥ ½(1 − T)(δ_a² + δ_b²) ≥ 0 with δ = w − w*, w*_a = w*_b = 1/(5+3T), others (1+T)/(5+3T), Σδ = 0. For T ≥ 1 the left side is ≤ 3/8 < r₀. Then r₀ ≤ r gives T ≤ (2 − 5r₀)/(3r₀ − 1) ≤ D (check H1).]
- **S3 (barycentric).** β_0 = 1 − Σs/D, β_k = s_k/D: β ≥ 0, Σβ = 1, s = Σ_v β_v s_v.
- **S4 (Gram).** Gram(p_j − p_0)_{j=1..4} = E(s) = Σ_v β_v E(s_v) ≻ 0 (H2). So e_j = p_j − p_0 is a basis.
- **S5 (coordinates).** x − p_0 = Σ γ_j e_{j+1}; a_j := (‖x − p_{j+1}‖² − ‖x − p_0‖²)/2 = ε_j/2 − (Eγ)_j. On the cell (by its definition): 0 ≤ a_j ≤ ½ and ‖x − p_{j+1}‖² = γᵀEγ − 2(Eγ)_j + ε_j ≤ 1. ‖x − y‖² = (γ_x − γ_y)ᵀE(γ_x − γ_y).
- **S6 (rule bounds = weak duality at the true s).** For x in the cell and a direction d at which the rule is valid: ⟨d, a(x)⟩ ≤ G_R(d; E(s)). B: from 0 ≤ a ≤ ½. Q, V (ν, θ ≥ 0, Θ = Σθ > 0, w = d + ν − 2θ): ⟨d,a⟩ ≤ ⟨d,a⟩ + Σν_j a_j + Σθ_j(1 − ‖x − p_{j+1}‖²) = −⟨Ew, γ⟩ − Θ γᵀEγ + ⟨w, ε⟩/2 + Θ ≤ wᵀEw/(4Θ) + ⟨w, ε⟩/2 + Θ (the difference is Θ (γ + w/(2Θ))ᵀE(γ + w/(2Θ)) ≥ 0).
- **S7 (affine interpolation).** G_R(d; E(s)) = Σ_v β_v G_R(d; E(s_v)) (G_R is affine in (E, ε) for fixed d; B is constant).
- **S8 (concavity).** √(dᵀE(s)d) ≥ Σ_v β_v √(dᵀE(s_v)d).
- **S9 (leaf lemma; this is what the certificate checks).** For a leaf (centre v₀, half-width h, facet axis ax), every x = T(v₀ + δ) with δ_ax = 0, |δ_i| ≤ h, and every vertex v: both rules are valid at ±x and G_{R+}(x; v) + G_{R−}(−x; v) < √(xᵀE(s_v)x). [Validity is linear in x, so the 8 corners suffice. F_v(δ) = G_{R+}(x) + G_{R−}(−x) − ⟨d₀,x⟩_{E_v}/√(d₀ᵀE_v d₀) (d₀ = Tv₀) is convex in δ (Q: convex quadratic since E_v ≻ 0; V: linear; B: convex), so its maximum is at a corner, where the check gives F_v < 0. Cauchy–Schwarz: ⟨d₀,x⟩_{E_v}/‖d₀‖_{E_v} ≤ ‖x‖_{E_v}.]
- **S10 (covering).** The leaves of the 8 facet trees (closed boxes) cover ∂[−1,1]⁴; T is invertible (H3).
- **S11 (conclusion).** For x ≠ y in the cell let d = γ_y − γ_x. Then ⟨d, a_x − a_y⟩ = dᵀEd = ‖x − y‖² and √(dᵀEd) = ‖x − y‖. Write T⁻¹d = λu, λ = ‖T⁻¹d‖_∞ > 0, u in a leaf, x' = Tu. By S6, S7, S9, S8: ‖x − y‖² = λ(⟨x',a_x⟩ + ⟨−x',a_y⟩) ≤ λ Σ_v β_v (G⁺_v(x') + G⁻_v(−x')) < λ Σ_v β_v ‖x'‖_{E(s_v)} ≤ λ‖x'‖_{E(s)} = ‖x − y‖. So ‖x − y‖ < 1; the cell is compact, so its diameter is attained and < 1. ∎

## 2. Rules (direction x of one side; x₀ = that side's direction at the leaf centre: +Tv₀ or −Tv₀)
- **B**: G = ½ Σ_j max(x_j, 0). Always valid.
- **Q zm ν⁰ θ**: ν_j = ν⁰_j − [j ∈ zm](x_j − x₀_j); valid iff ν ≥ 0, θ ≥ 0, Θ = Σθ > 0; G = wᵀE_v w/(4Θ) + ⟨w, ε_v⟩/2 + Θ, w = x + ν − 2θ.
- **V sm zm g** (sm, zm partition {0,1,2,3}, sm ≠ ∅): g_S = Σ_{j∈sm} g_j, require 1 − g_S > 0; Θ = Σ_{j∈sm} x_j / (2(1 − g_S)) > 0; θ_j = (x_j + 2Θg_j)/2 ≥ 0 (j ∈ sm); ν_j = −x_j − 2Θg_j ≥ 0 (j ∈ zm). Then w = −2Θg identically and G = Θ(1 + gᵀE_v g − ⟨g, ε_v⟩).

## 3. File format (whitespace-separated tokens; all numbers are integers)
```
P7CERT 1
R0 n d                    r0 = n/d
D N e                     D = N / 2^e   (vertices 0 and D e_k)
SCALE k                   rule numbers and T entries are integers / 2^k
T t11 t12 ... t44         T (row-major), / 2^k
FACET ax sg  <tree>       8 times (ax ∈ 0..3, sg ∈ {−1, 1}); root = facet {v_ax = sg, |v_i| ≤ 1}: centre sg·e_ax, half-width 1
tree := N tree×8 | L rule rule        (L: rule for +x, then rule for −x)
rule := B | Q zm n1 n2 n3 n4 t1 t2 t3 t4 | V sm zm g1 g2 g3 g4
```
Children of a node (centre c, half-width h): for a = 0..7, centre c + Σ_{q=0..2} (bit q of a ? +h/2 : −h/2)·e_{f_q}, half-width h/2, where f_0 < f_1 < f_2 are the free coordinates (≠ ax).
**Checks:** H1: 3/8 < r0 < 2/5 and D ≥ (2 − 5r0)/(3r0 − 1). H2: E(s_v) ≻ 0 for the 11 vertices (exact LDLᵀ). H3: det T ≠ 0. Per leaf, per corner c (8), per vertex v (11): x = T v_c, d₀ = T v₀; G⁺ = G_{R+}(x), G⁻ = G_{R−}(−x) valid; L = G⁺ + G⁻, n = d₀ᵀE_v d₀, m = d₀ᵀE_v x; require m > 0 and (L ≤ 0 or L²·n < m²). Size: ≈ 2,444 × 8 × 11 ≈ 2.2·10⁵ corner checks, each ≈ 100 rational operations (p7lean_check.py: 2.5 CPU-minutes).

## 4. Status and reviews
- S1–S5, S6 (Lemma D), S7–S8 and the vertex reduction (Lemma S + Lemma V: convexity in s, 11 vertices): reviewers NO GAPS (2026-12-01 ≈23:58; 2026-12-02 01:10 UTC, fresh reviewer on the vertex method).
- S9 in this corner form (Cauchy–Schwarz + convexity in δ, exact rational check, rules B/Q/V as in §2): fresh reviewer 2026-12-02 ≈02:24 UTC NO GAPS.
- lean_cert_0.3914.txt: generated by p7lean.c (interval arithmetic), verified exactly by p7lean_check.py: CERTIFICATE OK (2,444 leaves, 7 min).
- lean_cert_0.38305.txt: generated (21,106 leaves, 15 min); exact check running (lean_check_0.38305.out).
