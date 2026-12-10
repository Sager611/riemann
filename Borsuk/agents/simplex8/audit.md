# Audit of the load-bearing R070 barriers (agent a research track as auditor, 2026-12-02)

Brief: review, review 2026-12-02_0015. Scope:
- n8: Lemma T, TREE Q7, NOGO "Index ceiling";
- graph: Theorem A_α, Lemma V;
- sph: Theorems B, V (and B″);
- cex4: B1–B6;
- self-audit of the simplex8 lines in R070.

Method:
- Read each statement and its full proof, and re-derived every step.
- Compared n8's lines with the external #156 text ([local path]: Thm 1.1, Prop 4.1, Thm 4.3, Thm 6.5, Cor 7.1).
- Constants recomputed: r_F = 0.3297840, arccos t₁ = 110.14799°, arccos(−1/√6) = 114.09484°.

Verdicts: OK = statement and proof agree, the NOGO line may carry it. REWORD = the proof is fine, but some integrated
wording claims more or less than is proved. GAP = a proof step fails.

**No GAP found.** Several REWORDs; one of them is critical (1e).

The audit itself was reviewed (2026-12-02). The review corrected §2c: ϑ(Ḡ) IS capped. The cap is the new Lemma V+
(proved; fresh reviewer, no gaps), and the corrected text is below.

| # | claim | proof | integrated wording | verdict |
|---|---|---|---|---|
| 1a | n8 Lemma T: compact X ⊂ ℝ^d ⇒ ind M(X) ≤ d, ind M′(X) ≤ d − 1; b(X) ≥ ind M + 1, ≥ ind M′ + 2 | correct | R070 fine | OK |
| 1b | T1: KG, SG, generalised Mycielski and Borsuk graphs with χ ≥ d + 2 have no homomorphism into a diameter graph in ℝ^d | correct | NOGO says "not diameter subgraphs" (weaker) | OK |
| 1c | T2 (no folding of ℝP³ → ℝ⁸, ℂP² → ℝ⁷, ℝP² → ℝ⁴) | correct | — | OK |
| 1d | R070: "every Lovász, box-complex or external-index lower bound is ≤ d + 1" | correct if "external-index" = the Borsuk–Ulam step (Prop 4.1, m ≥ N_k) | ambiguous | REWORD (minor) |
| 1e | NOGO l.32: "topological lower bounds of compact sets in ℝ^d are ≤ d + 1" | not what is proved | **false as worded**: external Thm 1.1 is a topological bound b ≥ 11 = d + 2 in ℝ⁹ | REWORD (critical) |
| 1f | TREE Q7, R070: "a disproof needs an equality-case or counting argument" | no such classification is proved | prunes too much | REWORD |
| 1g | n8 T3: "10 parts need ind M(X) = 8 exactly and an equality-case obstruction at 9 labels" | true only for one-step index + equality arguments | false as a property of counterexamples | REWORD |
| 2a | graph Theorem A_α: α(G) ≤ 2 ⇒ χ ≤ d + 1, N ≤ 2d + 2 | correct | fine | OK |
| 2b | graph ledger/STATUS: "χ ≤ pos(J − D)" | not in the note; follows by interlacing | — | REWORD (add 2 lines) |
| 2c | graph Lemma V: χ_v = ϑ′(H̄) ≤ d + 1; nonnegative-weight Hoffman ≤ d + 1; ϑ(H̄) ≤ d + 1 if spherical with ρ ≤ R | correct | graph STATUS "eigenvalue/theta certificates never prove a counterexample" is true, but the note proves it only for ϑ′ | REWORD: add Lemma V+ (§2), which caps ϑ(H̄) and signed Hoffman for every finite X |
| 3a | sph Theorem B: finite spherical, θ ∈ (90°, 110.148°) ⇒ 5 parts | correct | NOGO l.31 lacks "finite" | REWORD |
| 3b | sph Theorem B″: θ ∈ (90°, 114.0948°) | correct | not yet integrated | OK |
| 3c | sph Theorem V: not ssd type ⇒ 5 parts, all θ ∈ (90°, 180°) | correct | not yet integrated | OK |
| 4 | a research track B1–B6 | correct | name clashes with other agents' lemmas; [lit] constants in B1, B5 | OK (B1–B4, B6); B5 OK mod [lit] |
| 5 | self: R070 "Theorem A(n): … 1.0176 for n = 9" | the maximum is numerical | — | REWORD |

---

## 1. n8: Lemma T, Q7 and the ℝ⁹ example

### What the proofs give (re-derived)

**Lemma T(b): key identity.** Let x, x′ ∈ supp μ⁺ and y, y′ ∈ supp μ⁻. Since all their cross distances are D,
⟨x − y, x′ − y′⟩ = D² − ½|x − x′|² − ½|y − y′|².
Averaging over P⁺⊗P⁻⊗P⁺⊗P⁻ gives |c⁺ − c⁻|² = D² − Var P⁺ − Var P⁻ ≥ D² − 2R_J² ≥ D²/(d + 1) > 0 (Jung). So Γ has no
zero, and ind M(X) ≤ d.

**Lemma T(a): test map.** A partition of unity subordinate to the thickened parts gives ‖Φ‖₁ = 1: a label positive in both
μ⁺ and μ⁻ would put a diametral pair into one part. On M′ the coordinate sum of Φ vanishes, so Φ maps into S^{m−2}.
Compactness of M(X): supports converge, so the condition supp × supp ⊆ R is weak*-closed.

**Lemma D, T1, T2.**
- T1: homomorphisms give ℤ₂-maps B₀(H) → M(X) and Hom(K₂, H) → M′(X). The index lower bounds for the graph classes are
  coind B₀ ≥ χ − 1:
  - Kneser graphs: Lovász;
  - Schrijver graphs: Björner–de Longueville;
  - generalised Mycielski graphs: Stiebitz;
  - Borsuk graphs: from the sphere.
- T2: Borsuk–Ulam applied to Γ∘φ_*∘σ on S^{N−1} → ℝ^{d+1}, valid for d ≤ N − 2.

**Hidden hypotheses.**
- X compact. For bounded X apply the lemma to cl X; b(X) = b(cl X).
- Parts have diameter strictly less than D.
- The bound ind M(X) ≤ d is non-strict, and equality occurs: S^{d−1}, and the cited source's ℝP³ ⊂ ℝ⁹ with ind M = 9 = d.

**Auditor's extension (same proof).** The cap also holds for the ε-thickened relation R_ε = {|x − y| ≥ D − ε} when
ε < D(1 − √(d/(d+1))) (for d = 8 that is 0.0572 D). The averaged identity then gives
|c⁺ − c⁻|² ≥ (D − ε)² − 2R_J² > 0.
For each finite cover of a compact X by sets of diameter < D there is ε(cover) > 0 below which the cover is also valid
for R_ε. Taking an optimal cover gives b(X) ≥ ind M_ε(X) + 1 for all ε ≤ ε(X) (the margin depends on X, not only on d).
Therefore even the strongest index bound, lim_{ε→0} ind M_ε(X) + 1, is ≤ d + 1. Near-diametral (Borsuk-graph-type)
thickenings cannot raise the index ceiling.

### Strict excess versus equality obstructions (the review's question)

**Proved.** No ℤ₂-index argument can force b ≥ d + 2. Here "index argument" means a lower bound of the form
b ≥ ind K + 1, with K a free ℤ₂-space that maps equivariantly into M(X) or M_ε(X). Examples: Lovász's N(G), B₀(G),
Hom(K₂, G), and the Borsuk–Ulam step of external #156 (Prop 4.1: m ≥ N_k). This is a strict-excess barrier.

**Not proved, and contradicted by the ℝ⁹ example.** "Topological arguments cannot force b ≥ d + 2."
- the cited source's Theorem 1.1 forces b ≥ 11 = d + 2 in ℝ⁹ for an index-tight set (ind M = 9 = d).
- The extra part comes from the equality case m = N_k: the test map F has mod-2 degree 1 and is surjective, all label
  pairs are edges (Prop 4.1); then support purity (Thm 4.3) and the 10-label combinatorics (Thm 6.5).
- Lemma T allows exactly this equality. So NOGO l.32 ("topological lower bounds … are ≤ d + 1") is contradicted by
  the cited source's Thm 1.1 and must be reworded.

**Not proved: "a disproof needs an equality-case or counting argument".** No classification of disproof methods is proved.
Lemma T says nothing about:
- (i) direct finite certificates: a finite X with χ(G) ≥ d + 2 certified by SAT/DRAT, whatever the "reason";
- (ii) colour-forcing gadgets (D11; only K_{n+1}-gadgets are dead, by simplex8's Theorem B);
- (iii) invariants not factoring through M(X), e.g. S_m-equivariant Hom(K_m, ·) bounds (graph's own scope remark);
- (iv) degree or characteristic-class arguments at m = d + 1 (this is the equality case);
- (v) counting or fractional bounds.

Some caps on (v) exist:
- cex4 B4 caps χ_f in ℝ⁴ for r ≤ 0.32978;
- Lemma V+ (§2) caps ϑ(Ḡ) ≤ d + 1 for every finite X.

Neither cap covers combinatorial counting in general.

**Not proved: "10 parts need ind M(X) = 8 exactly" (n8 T3).**
- It holds only for an argument of the form "index base + one equality step", which gives b ≥ ind + 2.
- A counterexample can have a topologically loose diameter graph, with χ − 1 > ind B₀. All known counting
  counterexamples (Kahn–Kalai, Bondarenko, Jenrich–Brouwer) are of this kind: χ ≥ d + 2 comes from |X|/α, while
  ind ≤ d by Lemma T. For Kahn–Kalai the excess χ − (d + 1) is unbounded.
- A multi-step equality analysis is not excluded either.

**Lanes that the over-wide wording would wrongly close.**
- D1, D2, Q4, Q6: finite searches with SAT/DRAT certificates.
- D11: K_{n+1}-free gadgets.
- P4 in ℝ⁴: its trigger "an invariant that can exceed 5" should read "a non-index invariant, or an equality obstruction
  at 5 labels on an index-tight X ⊂ ℝ⁴".
- The n8 lane trigger ("non-spectral index-tight set with an equality obstruction at 9 labels") is correct for
  continuum/external-type routes only.

### Wording the integrated lines may carry
- **NOGO (replace l.32):** "Index ceiling (all d) — for compact X ⊂ ℝ^d the ℤ₂-index of the box space of the diameter
  relation (also ε-thickened, ε < D(1 − √(d/(d+1)))) is ≤ d. So index lower bounds give at most d + 1 parts: Lovász N(G),
  B₀(G), Hom(K₂,·), and the Borsuk–Ulam step of external #156. Kneser/Schrijver/generalised-Mycielski/Borsuk graphs with
  χ ≥ d + 2 admit no homomorphism into a diameter graph in ℝ^d. NOT excluded: equality-case obstructions at ind = d
  (external ℝP³ ⊂ ℝ⁹: ind 9, b ≥ 11), counting, gadgets, direct SAT/DRAT certificates — agents/n8/lemma_T.md, R070,
  agents/simplex8/audit.md."
- **TREE Q7, status cell:** "proved: index bounds ≤ d + 1 (Lemma T); ϑ(Ḡ) and all signed Hoffman bounds ≤ 1/(1 − 2r) ≤ d + 1 (Lemma V+);
  α ≤ 2 ⇒ χ ≤ d + 1 (A_α). Beyond them a disproof needs non-index input (an equality obstruction at ind = d as in ℝ⁹,
  counting, gadgets, or a direct finite certificate). This lists what is excluded; it is not a proved classification."
- **R070 1d:** "external-index" → "the Borsuk–Ulam (index) step of external #156, not its equality-case step".

## 2. graph: Theorem A_α and Lemma V

**Theorem A_α — OK, all steps re-derived.**
- (F1): J − D is PSD on 1^⊥.
- (F2): rank ≤ d + 2.
- (F3): the kernel argument.
- (F4): Rosenfeld's bound, using tr W = 0 and tr W³ = 0 since α ≤ 2.
- (F5): the Perron–Frobenius step λ₀ + λ_min(U) ≤ 0, and the y-substitution with Σy³ = m′ − 3λ₀λ_k(λ₀ + λ_k).
- BL: Jensen on the C¹ convex g; the equality case forces equal values.
- Tutte–Berge: χ = N − ν(H) = Σ⌈|C|/2⌉.
- Block diagonality: different components of H − S are at distance exactly 1.
- Rank counting in both cases.

Hidden hypotheses:
- All distances ≤ 1, with G = unit pairs; repetitions allowed (they give the sharp 2d + 2).
- "Finite" is automatic: every finite subset has ≤ 2d + 2 points, so |X| ≤ 2d + 2.

Cosmetic: Yi's paper is cited as Zenodo 23567485 in the note and in R070, but as arXiv:2610.40367 in the graph STATUS.

**"χ ≤ pos(J − D)" (ledger, STATUS) — REWORD.** True, but the note does not prove it. The missing step:
- Case (i): Σ⌈|C|/2⌉ ≤ rank M[Y] = pos M[Y].
- Case (ii): ≤ rank − 1 = pos M[Y].
- Interlacing gives pos M[Y] ≤ pos(J − D), and pos(J − D) ≤ 1 + rank(P(J − D)P) ≤ d + 1.

Add these lines to the note, or drop "pos(J − D)" from the ledger and STATUS.

**Lemma V — proof OK.**
- Jung lift: unit vectors; on edges ⟨u_i, u_j⟩ = (|v_i−c|² + |v_j−c|² − 1)/(2R²) ≤ −1/d.
- Nonnegative-weight Hoffman bound: Perron vector x ≥ 0, U′ = diag(x)·Gram·diag(x) ⪰ 0, so
  0 ≤ ⟨B − λ_min I, U′⟩ ≤ −λ_max/d − λ_min.
- Spherical case: the strict colouring is exactly −1/d on edges, and needs ρ ≤ R.

**Lemma V — scope (REWORD), corrected by audit review 2026-12-02.** The note's proof covers χ_v = ϑ′(H̄) and Hoffman ratios
with entrywise nonnegative weights. Its integrated consequence ("eigenvalue/theta certificates never prove a counterexample")
is nevertheless true for every finite diameter graph, by Lemma V+.

**Lemma V+.** Let X = (p_i) ⊂ ℝ^d be finite, with all distances ≤ 1 and squared circumradius r (centre 0), and let
H ⊆ G(X) be a graph on the index set (homomorphic preimages allowed). Then every symmetric B ≠ 0 with zero diagonal,
supported on E(H) (any signs), satisfies 1 + λ_max(B)/|λ_min(B)| ≤ 1/(1 − 2r) ≤ d + 1. Hence ϑ(H̄) ≤ 1/(1 − 2r) ≤ d + 1.
*Proof (the audit's reviewer).* Let x be a unit λ-eigenvector, λ = λ_max > 0 > μ = λ_min. On supp B, |p_i − p_j|² = 1, so
λ = Σ B_ij x_i x_j |p_i − p_j|² = 2λS − 2Σ_r z_rᵀBz_r, with S = Σ x_i²|p_i|² ≤ r and z_r = (x_i p_{i,r})_i.
Since z_rᵀBz_r ≥ μ|z_r|² and Σ_r |z_r|² = S, we get λ ≤ 2(λ − μ)S ≤ 2(λ − μ)r, i.e. 1 + λ/|μ| ≤ 1/(1 − 2r).
ϑ(H̄) equals the maximum of these signed Hoffman ratios (Lovász 1979, Thm 6). Direct check of "≤": for an optimal
ϑ-matrix Z ⪰ 0 with tr Z = 1 and zeros on E(H̄), put B = D⁻¹ZD⁻¹ − I with D = diag(√Z_ii) (rows with Z_ii = 0 deleted).
Then λ_min(B) ≥ −1, and the Rayleigh quotient at D1 is ϑ(H̄) − 1. ∎
Jung gives 1 − 2r ≥ 1/(d + 1) > 0, so the division is legitimate. The value at B = 0 is taken as the baseline 1.

**Status: PROVED.** Fresh reviewer 2026-12-02: NO GAPS (two cosmetic points, applied above). The reviewer adds that the
direct SDP step alone proves (b): 1 + λ_max/|λ_min| ≥ 1 + λ_max ≥ ϑ(H̄).
- Sharp: the regular unit d-simplex (ϑ = d + 1 = 1/(1 − 2r)) and the regular pentagon with unit diagonals
  (ϑ(C̄₅) = √5 = 1/(1 − 2r)).
- Scope: any H whose edges have length 1, including homomorphic preimages.
- Numerical sanity check (thetacheck.py): 23 non-spherical ℤ²/ℤ³/ℤ⁴ ball sets with up to 44 points. ϑ(Ḡ) ∈ {2, √5}
  was always ≤ 1/(1 − 2r) ∈ [2, 2.87].
- This is cex4's B6 bound 1/(1 − 2r), lifted from ϑ′ to ϑ and to signed Hoffman bounds.
- Novelty: exact statement NOT FOUND. Closest framework: Bachoc–Nebe–Oliveira–Vallentin,
  arXiv:0801.1059 (theta bounds for distance graphs).

The earlier version of this audit said that Lemma V does not cover the items below; that was **wrong** about what is true.
The items are now covered by Lemma V+.
- Signed-weight Hoffman bounds. For any symmetric B supported on E(H) with zero diagonal, of any sign pattern,
  χ ≥ 1 + λ_max(B)/|λ_min(B)| is valid. Proof: restrict a top eigenvector to the colour classes, omitting classes where it vanishes;
  the compression has zero diagonal and λ_max as an eigenvalue; interlacing gives λ_max + (k − 1)λ_min ≤ 0 (B ≠ 0).
- The maximum of these signed bounds equals ϑ(H̄) ≥ ϑ′(H̄).
- Both are capped for every finite X by Lemma V+, so no Lovász-ϑ or signed-Hoffman certificate can prove a
  counterexample. This cap does not extend to other spectral or SDP hierarchies (e.g. Lasserre levels, or χ_f-type
  bounds above ϑ).

**NOGO (replace l.33); Lemma V+ has its fresh-reviewer verdict (no gaps):** "ϑ and α ≤ 2 bounds (all d) — for finite
X ⊂ ℝ^d of diameter 1 with squared circumradius r, Lovász ϑ(Ḡ), and every Hoffman ratio bound with edge weights of any
sign, is ≤ 1/(1 − 2r) ≤ d + 1 (Lemma V+; Lemma V gives ϑ′ ≤ d + 1). α(G) ≤ 2 ⇒ χ ≤ d + 1 and |X| ≤ 2d + 2 (A_α) —
agents/graph/notes/A_alpha2.md, B_graph_caps.md, agents/simplex8/audit.md, R070."

## 3. sph: Theorems B, B″, V (finite spherical sets in ℝ⁴)

**Lemmas 1–9 re-derived.**
- Lemma 1, cap: open cap of radius θ/2; neighbours of p and q have ⟨y, m⟩ ≤ h₀.
- Lemma 2: the region {α + tβ ≥ t, tα + β ≥ t, α + β ≤ 1} is the triangle (p, q, c₀). Its bilinear minimum t is
  attained at vertex pairs, giving ⟨π_x, π_y⟩ ≤ 0.
- Lemma 3: |c₀|² = 2t²/(1+t) < 1 iff t > −1/2.
- Lemma 4: colour 5 = B5 ∪ {p}; same-quarter projections have a positive inner product; q gets the free quarter.
- Lemma 5: ν ⟂ q, ν ⟂ p, and ⟨π_y, ν⟩ ≤ sinθ·κ(1 − ⟨v_y, v_p⟩) ≤ 0.
- Lemma 6: Carathéodory, μ ≥ t/(1 + t).
- Lemma 7, far point: (cos s − 1)cos δ ≥ (1/√2) sin δ sin s, then the tan(s/2) bound.
- Lemma 8: ⟨v_y, a⟩ ≥ t·tan(φ/2)/sinθ.
- Lemma 9: π_y = sinθ(v_y − ⟨v_y, v_p⟩v_p).

**Theorem B.**
- Six positive-degree points of ℝ⁴ contain a pair with ⟨q, x⟩ ≥ 0.
- c = |t|/sinθ < 1.
- The case δ ∈ (90°, ρ] reduces to 4t³ + 4t² − 2t − 1 < 0. This cubic is strictly decreasing on (−1/2, 0) and has a
  single root t₁.
- Lemma 7 + Lemma 9 give a free closed quarter, which contains a half-open one.

**Theorem B″.**
- Step 1 with c < √((1+2t)/(3+2t)).
- Exact constants: cos φ₀ = (4t³ + 4t² − 2t − 1)/D and cos φ₀ − |t| = (1 + t)(6t² − 1)/D, with D = 1 + 2t + 2t².
- A 6-vertex-critical Y has minimum degree ≥ 6 (D5), is K₄-free (t < −1/3) and has |Y| ≥ 10 (Turán; |Y| = 9 forces
  K_{3,3,3}).
- Welch's bound max⟨y, y′⟩² ≥ (N − 4)/(4(N − 1)) ≥ 1/6 contradicts the strict bound |⟨y, y′⟩| < 1/√6.

**Lemma D5.** The perfect-cross argument checked: Γ′ ≠ Γ″, otherwise a = −v₁; then c = −d is impossible.

**Theorem V.**
- I is open, and u* ∉ X.
- Geodesic exit points b(w) are injective in w.
- Points with ≥ 2 active constraints lie in a finite union of circles and points, whose directions form a null set.
- Pigeonhole over x₀; finitely many great-circle points excluded.
- Lemma 4 is then applied to X ∪ {b} with N(b) = {x₀}.
- Remark (3), the ssd structure: tx lies in the relative interior of a facet; deg ≥ 4.

**Hidden hypotheses.**
- **Finite X (essential).** The quarter colouring is not a closed cover, so infinite spherical sets are not covered.
- X lies on a sphere, and θ is measured from that sphere's centre. If X is not full-dimensional the sphere is a choice;
  the theorem applies to any choice that puts θ in range.
- Intervals are open at arccos t₁ and arccos(−1/√6).
- Theorem V needs ⟨u, x⟩ > t strictly.
- "ssd type" here means B(0, |t|) ⊆ conv X (D14's r_in = c). It is weaker than Lovász's strongly self-dual polytope (it
  does not require every facet to be tangent).
- Still pending (not used by B, B″ or V): Lemma Tri120 and its corollary "minimum degree ≥ 6 at θ = 120°".

**NOGO (replace l.31):** "Spherical sets (n = 4) — every FINITE X on a 3-sphere with diametral angle
θ ∈ (90°, arccos(−1/√6) ≈ 114.0948°) splits into 5 parts (Theorem B″; B: θ < 110.148°). For every θ > 90°, a finite X
with some point of the sphere at angle < θ from all of X (not ssd type, i.e. B(0, |cos θ|) ⊄ conv X) splits into
5 parts (Theorem V) — agents/sph/notes/edgeplane.md, R070."

TREE D13 window: [114.0948°, 131.81°), ssd type only.

## 4. cex4: B1–B6

| item | check | hidden hypotheses / [lit] | verdict |
|---|---|---|---|
| B1 (Lemma C, Cor C′) | the circumball of K_k is the minimal ball (Σ\|s_i − z\|² = Σ\|s_i − g\|² + k\|z − g\|²); r ≥ (k−1)/(2k) | any bounded X, any d. [lit] minimum orders: triangle-free 6-chromatic ≥ 32 (Goedgebeur), K₄-free 6-chromatic ≥ 16 (F_v(2⁵;4) = 16); not re-checked | OK mod [lit] |
| B2 (Lemma V-variance, Lemma H) | 1 = Var_p + Var_q + \|ā − b̄\|², Var_p ≤ ½(1 − Σp²); affine map on chains of Hom(K₂, G) | finite X; diameter ≤ 1 needed for Var_p ≤ ½(1 − Σp²). Same content as n8's Lemma T (finite case): merge into one NOGO line | OK |
| B3 (Lemma T-trivial) | colour classes onto simplex vertices; the penalty minimum is attained (compact modulo translation) | coincident vertices allowed. For distinct points the R069 χ − 1 realisations stay numerical | OK |
| B4 (Lemma F) | monotonicity ∂cos∠/∂a ∝ a² − b² + 1 > 0; cap measure (φ − sin φ)/(2π) on S³; LP duality | d = 4 only; r = squared radius of the smallest enclosing ball, centre 0. r_F = 0.3297840 (recomputed) | OK |
| B5 (Lemma W) | projection to v^⊥ | [lit] d₅(3) ≤ 0.9425, d₄(3) ≤ 0.98 not re-checked; weak | OK mod [lit] |
| B6 (Lemma S) | unit vectors (x − c)/\|x − c\|, edge angle ≥ arccos(1 − 1/(2r)); k = 1/(1 − 2r) ≤ d + 1 (Jung) | χ_v = ϑ′; the same bound holds for ϑ by Lemma V+ (§2) | OK |

Further notes:
- **Name clashes.** cex4 "Lemma V" ≠ graph "Lemma V"; cex4 "Lemma T" ≠ n8 "Lemma T"; cex4 "Lemma S" ≠ n8 "Lemma S";
  cex4 "Lemma F" ≠ notes/p22 "Lemma F". There are also several "Theorem A/B" (simplex8, sph, graph). Integrated lines
  should prefix the agent, e.g. "cex4-B6", "sph-B″", "simplex8-B".
- **Outside B1–B6, STATUS-level.**
  - "M(K5) 0.40032 (> 2/5: independent proof of R006)" is numerical until rational SDP dual certificates exist.
  - The φ*₄ verdicts are heuristic; cex4 already says so.

**NOGO lines (cex4).**
- "cex4-B1 — K_k ⊆ G(X) ⇒ r ≥ (k−1)/(2k) (any d). In ℝ⁴: r < 1/3 ⇒ triangle-free (≥ 32 points, [lit]); r < 3/8 ⇒
  K₄-free (≥ 16 points, [lit])."
- "cex4-B4 (d = 4) — χ_f(G(X)) ≤ 2π/(φ − sin φ), φ = arccos(1 − 1/(2r)). For r ≤ 0.32978 no fractional-colouring or
  independence-ratio (weighted |X|/α) certificate can show χ ≥ 6." This does not exclude every combinatorial counting
  argument (audit review). The Lovász-ϑ part is superseded for all r by Lemma V+: ϑ ≤ 1/(1 − 2r) ≤ 5.
- "cex4-B6 (any d) — χ_v(G(X)) ≤ 1/(1 − 2r) ≤ d + 1. In ℝ⁴: ≤ 4 for r ≤ 3/8, ≈ 4.31 at r = 0.384."
- "cex4-B5 — if every diametral direction has |⟨u, v⟩| < 0.3342 for one unit v, then 5 parts (mod [lit] d₅(3) ≤ 0.9425)."
- B2 and B3 go into the index-ceiling line of §1, as homomorphism and trivial-realisation remarks.

## 5. Self-audit (simplex8 lines in R070)
- "Theorem A(n) … 1.0176 for n = 9" → "> 1 for n = 9". An explicit two-level pair has distance ≈ 1.0176: |S| = 6,
  |T| = 5, S ∩ T = {0}. This lower bound is exact (closed-form two-level points). That 1.0176 is the maximum is numerical
  only (cellmax2.py).
- The n = 3–8 claims and Theorem B are as proved in proof.md: reviewer no gaps, certificates fail-closed via
  run_certs.sh.
- Naming: the NOGO line "Regular simplex (n = 3–8)" is fine. My earlier suggestion to call it "Q7" clashes with the
  index-ceiling Q7; drop it.

## 6. Beyond the priority list: p7cert (n = 4 primary target; light audit)

**Theorem P7(1957/5000), reduction part — OK.** Re-derived:
- **Lemma C** (contacts): r > 3/8 forces 5 affinely independent contacts with λ > 0, by Jung in ℝ³.
- **Lemma E**: Jung identity r = Σλ_aλ_b q_ab. g is strictly concave (Hessian eigenvalues −1, −1 ± d), so its unique
  maximiser is the symmetric λ_a = λ_b = 1/(5 + 3d), with value exactly (2 + d)/(5 + 3d). Hence d_max(0.3914) =
  215/871, and contact edges are ≥ 0.86785.
- **Lemma R**: r = max_μ Σμμq (variance identity); monotone in q; concave quadratic on the affine hull.
- **Lemma D**: Lagrangian; completing the square gives G = wᵀEw/(4Θ) + ⟨w, ε⟩/2 + Θ, which is affine in s.
- **Lemma L**: a_j = ⟨x − o, p_1 − p_j⟩ gives ‖a‖_{E⁻¹} = |x − o| ≤ √(1 − r).
- The diameter formula via the dual norm.

Hidden hypotheses:
- K compact (closure for bounded K); r ≥ r₀ > 3/8.
- The cells are those of the 5 Lemma-C contacts; ties go to the smallest index.
- diam K′_i < 1 is a maximum over a compact set, so there is no strict-margin gap.

**Computational part — superseded by the full audit: audit_p7.md (2026-12-02).**
- There, every cert leaf of 0.3914, 0.388, 0.386 and 0.385 is re-certified by an independent certifier (icert.c).
- The cover is re-checked exactly with own code.
- p7cert.c has a minor implementation gap, closed by a 3-line fix.
- The earlier label "certified (interval, single implementation)" is replaced by "certified, two independent
  implementations" for those levels.

**Lemma REG (regular contacts, analytic) — OK.**
- I re-verified the point identity (every j), the pair identity, G2 and G3 with my own sympy script
  (audit_reg_check.py; all True). p7cert's regular_identities.py also passes.
- This independently confirms simplex8's Theorem A(4): cell diameter ≤ √(41/50) < 0.906.
