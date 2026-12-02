# LEAN_CERT — P7Cell and P7Pow as finite exact checks (agent p7cert, for agent lean4)

**Certificates (unified format P7POW, rules B/Q/M, `SYM 1`; exact checker powlean_check.py, Fractions only; generator powlean.py, untrusted):**

| file | statement | r₀ | β | leaves | size | exact check |
|---|---|---|---|---|---|---|
| cell_cert_0.3914.txt | P7Cell r₀ | 1957/5000 | 0 | 249 | 103 KB | OK |
| cell_cert_0.38302.txt | P7Cell r₀ | 19151/50000 | 0 | 5,849 | 1.25 MB | OK |
| pow_cert_0.3795.txt | P7Pow(r₀, β) | 759/2000 | 1/4 | 5,436 | 2.17 MB | OK |

Legacy: lean_cert_0.3914.txt (format P7CERT 1, rules B/Q/V, 8 facets, 2,444 leaves, checker p7lean_check.py: OK). Exact checks: aws/pmcheck_*.out (K = −1 structure, K = 0, 2, 4, 6 facets).

**Targets.** Hypotheses of lean4's `P7Cell r₀`: p : Fin 5 → E, w, o, r with dist(p a, o)² = r, dist(p a, p b) ≤ 1, w > 0, Σw = 1, Σ w a • p a = o, r₀ ≤ r.
- P7Cell r₀: every `contactCell p i = {x | ∀ j, dist x (p i) ≤ dist x (p j) ∧ dist x (p j) ≤ 1}` has diameter < 1.
- P7Pow(r₀, β): with D_a = Σ_{b≠a}(1 − dist(p a, p b)²), w_a = β·D_a, every `powerCell p i = {x | ∀ j, ‖x − p i‖² − w_i ≤ ‖x − p j‖² − w_j ∧ dist x (p j) ≤ 1}` has diameter < 1. β = 0 gives contactCell (squares are monotone), so P7Cell r₀ = P7Pow(r₀, 0). The cells are closed and bounded (compact); if empty, diam = 0. They cover ⋂_j B(p_j, 1) ⊇ K (x lies in the cell of argmin_a ‖x − p_a‖² − w_a), so P7Pow(r₀, β) ⇒ Splits K for r ≥ r₀.

## 1. Proof (cell index 0; other i: apply to p ∘ (0 i), hypotheses and D_a are permutation invariant)
PR = (0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4),(3,4); q_k = dist(p a, p b)², s_k = 1 − q_k ∈ [0,1] for PR[k] = (a,b).
E(s) ∈ ℝ⁴ˣ⁴: E_jj = q_{0,j+1}, E_jk = (q_{0,j+1} + q_{0,k+1} − q_{j+1,k+1})/2; ε(s) = diag E(s); D_a(s) = Σ_{k ∋ a} s_k; c_j(s) = β(D_{j+1}(s) − D_0(s))/2. All affine in s with rational coefficients. Vertices s_0 = 0, s_k = D·e_k (k = 1..10).
- **S1 (Jung).** r = Σ_{a<b} w_a w_b q_ab [expand ‖Σ_a w_a(p_a − o)‖² = 0 with ⟨p_a − o, p_b − o⟩ = r − q_ab/2].
- **S2 (total defect).** Σ_k s_k ≤ D. [c_k = w_a w_b, T = Σs_k: r ≤ (1 − Σw²)/2 − c_{k*}T, k* = argmin c. For w in the simplex, 0 ≤ T ≤ 1: (1 − Σw²)/2 − T w_a w_b ≤ (2+T)/(5+3T), gap = ½|δ|² + Tδ_aδ_b ≥ ½(1 − T)(δ_a² + δ_b²) ≥ 0, δ = w − w*, w*_a = w*_b = 1/(5+3T), others (1+T)/(5+3T). T ≥ 1 gives r ≤ 3/8 < r₀. So T ≤ (2 − 5r₀)/(3r₀ − 1) ≤ D (H1).]
- **S3.** β_0 = 1 − Σs/D, β_k = s_k/D: β ≥ 0, Σβ = 1, s = Σ_v β_v s_v.
- **S4.** Gram(p_j − p_0)_{j=1..4} = E(s) = Σ_v β_v E(s_v) ≻ 0 (H2); e_j = p_j − p_0 is a basis.
- **S5.** x − p_0 = Σγ_j e_{j+1}; a_j := (‖x − p_{j+1}‖² − ‖x − p_0‖²)/2 = ε_j/2 − (Eγ)_j. On the cell: c_j ≤ a_j ≤ ½, ‖x − p_0‖² = γᵀEγ ≤ 1, ‖x − p_{j+1}‖² = γᵀEγ − 2(Eγ)_j + ε_j ≤ 1. ‖x − y‖² = (γ_x − γ_y)ᵀE(γ_x − γ_y).
- **S6 (weak duality).** Multipliers ν, θ ∈ ℝ⁴₊, θ₀₀ ≥ 0, Θ′ = Σθ + θ₀₀ > 0, w = x + ν − 2θ: ⟨x,a⟩ ≤ ⟨x,a⟩ + Σν_j(a_j − c_j) + Σθ_j(1 − ‖x − p_{j+1}‖²) + θ₀₀(1 − ‖x − p_0‖²) = ⟨w,ε⟩/2 − ⟨Ew,γ⟩ − Θ′γᵀEγ − ⟨ν,c⟩ + Θ′ ≤ G_Q := wᵀEw/(4Θ′) + ⟨w,ε⟩/2 − ⟨ν,c⟩ + Θ′ (gap Θ′(γ + w/(2Θ′))ᵀE(γ + w/(2Θ′)) ≥ 0). Also ⟨x,a⟩ ≤ G_B := Σ_j max(x_j c_j, x_j/2).
- **S7 (vertex interpolation).** For fixed x and multipliers, G_Q is affine in (E, ε, c), hence in s: G_Q(s) = Σ_v β_v G_Q(s_v). G_B is convex in s: G_B(s) ≤ Σ_v β_v G_B(s_v).
- **S8.** √(xᵀE(s)x) ≥ Σ_v β_v √(xᵀE(s_v)x) (concavity).
- **S9 (leaf lemma; checked by the certificate).** Leaf: centre v₀, half-width h, facet axis ax; u = v₀ + Σ_q t_q h e_{f_q}, t ∈ [−1,1]³; x(u) = Tu; d₀ = Tv₀. Weights μ_c(u) = Π_q(1 + σ_q(c)t_q)/2 ≥ 0 (σ_q(c) = ±1 by bit q of c): Σμ_c = 1, Σμ_c corner_c = u, x(u) = Σμ_c x_c. Each rule's bound at u is ≤ Σ_c μ_c (its bound at corner c): Q (ν affine in x, θ fixed) and B are convex in x with validity affine in x; M uses m(u) = Σμ_c m_c, and G_Q is jointly convex in (x, m) on Θ′ > 0 (perspective of a convex quadratic). Hence F_v(u) := G⁺_v(x(u)) + G⁻_v(−x(u)) − ⟨d₀,x(u)⟩_{E_v}/‖d₀‖_{E_v} ≤ Σ_c μ_c F_v(corner c) < 0 by the corner check, and Cauchy–Schwarz gives ⟨d₀,x⟩_{E_v}/‖d₀‖_{E_v} ≤ ‖x‖_{E_v}.
- **S10 (covering).** The leaves (closed boxes) of the facet trees cover the facets; with `SYM 1` only facets (ax, −1): every u ≠ 0 has u/‖u‖_∞ or −u/‖u‖_∞ in one, and S11 may swap x, y. T invertible (H3).
- **S11.** For x ≠ y in the cell, d = γ_y − γ_x: ⟨d, a_x − a_y⟩ = dᵀEd = ‖x − y‖². T⁻¹d = λu (λ = ‖T⁻¹d‖_∞ > 0, u in a leaf, swapping x, y if needed), x′ = Tu: ‖x − y‖² = λ(⟨x′,a_x⟩ + ⟨−x′,a_y⟩) ≤ λΣ_vβ_v(G⁺_v(x′) + G⁻_v(−x′)) < λΣ_vβ_v‖x′‖_{E(s_v)} ≤ λ‖x′‖_{E(s)} = ‖x − y‖ (S6, S7, S9, S8; multipliers fixed at u). So ‖x − y‖ < 1; compactness gives diam < 1. ∎

## 2. Rules (x = direction of one side; x₀ = that side's direction at the leaf centre, +Tv₀ or −Tv₀)
- **B**: G = Σ_j max(x_j c_{v,j}, x_j/2). Always valid.
- **Q zm ν⁰ θ θ₀₀**: ν = ν⁰ − Π_zm(x − x₀) (bit j of zm: ν_j adapts); valid iff ν ≥ 0, θ ≥ 0, θ₀₀ ≥ 0, Θ′ > 0; G = G_Q.
- **M** m_0 … m_7 (m_c = (ν_c, θ_c, θ₀₀_c), one per corner): valid iff each m_c ≥ 0 and Θ′_c > 0; at corner c, G = G_Q with multipliers m_c.
- Legacy V (P7CERT 1 only): V sm zm g: Θ = Σ_{j∈sm} x_j/(2(1 − g_S)) > 0, θ_j = (x_j + 2Θg_j)/2 ≥ 0 (j ∈ sm), ν_j = −x_j − 2Θg_j ≥ 0 (j ∈ zm), G = Θ(1 + gᵀE_v g − ⟨g, ε_v⟩); β = 0 and no θ₀₀.

## 3. Format P7POW (whitespace-separated integer tokens)
```
P7POW 1
R0 n d                 r0 = n/d
BETA n d               beta = n/d (0 1 for contact cells)
D N e                  D = N / 2^e   (vertices 0 and D e_k)
SCALE k                rule numbers and T entries are integers / 2^k
T t11 t12 ... t44      T row-major / 2^k
SYM 1                  optional: exactly the 4 facets with sg = -1 follow
FACET ax sg <tree>     root: centre sg·e_ax, half-width 1
tree := N tree×8 | L rule rule          (rule for +x, then for −x)
rule := B | Q zm n1 n2 n3 n4 t1 t2 t3 t4 t00 | M (n1 n2 n3 n4 t1 t2 t3 t4 t00)×8   (corners c = 0..7)
```
Children of (centre c, half-width h): a = 0..7, centre c + Σ_{q=0..2}(bit q of a ? +h/2 : −h/2)e_{f_q}, half-width h/2; f_0 < f_1 < f_2 the free coordinates. Corner c of a leaf: bit q of c chooses ±h along f_q.
Legacy P7CERT 1: no BETA (β = 0), no SYM (8 facets), rules B | Q zm n1..n4 t1..t4 (θ₀₀ = 0) | V sm zm g1..g4.
**Checks.** H1: 3/8 < r0 < 2/5, D ≥ (2 − 5r0)/(3r0 − 1). H2: E(s_v) ≻ 0, 11 vertices (exact LDLᵀ). H3: det T ≠ 0. Per leaf, corner c, vertex v: x = Tu_c, d₀ = Tv₀, both rules valid, L = G⁺_v(x) + G⁻_v(−x), n = d₀ᵀE_v d₀, m = d₀ᵀE_v x; require m > 0 and (L ≤ 0 or L²n < m²). Cost: leaves × 88 corner checks (pow_cert_0.3795: 4.8·10⁵ checks, ≈ 1 CPU-hour in Python Fractions).

## 4. Numerics behind the certificates
Vertex method for power cells (powvert.py; shared multipliers over the 11 vertices, worst direction after 2,500 samples + 25 refinements), β = ¼: r₀ = 0.3795 → −0.0044, 0.3793 → −0.0016, 0.3791 → +0.0014 (fails); β = 0.27: 0.3793 → −0.00002. The circumball is not needed (identical values with and without). Direct primal check at the F2 vertex (r₀ = 0.3795, β = ¼): cell diameters 0.953/0.979 (crux's adversary: 0.979).

## 6. Mid5, partial (2026-12-02): light contact / split apex ⇒ T4h (R5_reduction.md)
**Statement (proved, reviewed 05:14 and 05:21 UTC).** 3/8 < r ≤ 0.38305, five contacts with weights λ: if λ_min ≤ 183/2000, or
min λ ≥ 183/2000 and λ_m|p_m − p_k| ≤ 13/256 for some m ≠ k, then the T4h cap rule on the four contacts ≠ m splits K.
**Lean obligations.** (1) identities Σ_b λ_b q_ab = 2r, Σ_{a,b≠m} λ_aλ_b q_ab = r(1 − 2λ_m) (algebra); (2) h = −λ_m z_m/(1 − λ_m) and the
frame orientation (width ≤ 1); (3) Lemma S4 (crux T4_note (e)) and Lemma S (§1 S2); (4) tetrahedron heights: polynomial inequality
det G₃ − c·det G₂ > 0 on [q_lo, 1]⁶ (tet_height_cert.py: 1,905 boxes, exact; Lean: interval/positivity certificate);
(5) barycentric coordinates of the projected fifth contact; (6) T4h itself = crux's T4 machinery with h ∈ three intervals —
its certificate is interval arithmetic (t4vert.c), not yet in an exact P7POW-like format.

## 5. Reviews
- Lemmas S + V (vertex reduction): NO GAPS (2026-12-01 ≈23:58; 2026-12-02 01:10 UTC).
- Corner lemma (S9, Q/B/V): NO GAPS (02:24 UTC). Whole chain S1–S11 → P7Cell (β = 0): GAPS only for the missing contactCell definition (added), then fresh reviewer NO GAPS (03:35 UTC).
- Power cells (S5–S7 with c(s), θ₀₀, rule B with c, covering, SYM): NO GAPS (03:45 UTC). Rule M (multilinear weights, joint convexity) + unified checker (β = 0): NO GAPS (03:51 UTC).
