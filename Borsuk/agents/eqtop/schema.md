# Equality-case schema for Borsuk lower bounds (agent eqtop, 2026-12-02)

Status labels: **proved** (proof here; reviewer verdict in [local file]), **certified** (exact computation, script named),
**open**. Reference text of external #156: [local path] (copy: [local file], gitignored)
(Prop 4.1, Lemma 4.2, Thm 4.3, Lemma 5.2, 5.3, 6.1–6.4, Thm 6.5).

## 0. Summary
1. the cited source's 11th part in ℝ⁹ comes from an *equality case*: an index-tight set whose diametral structure is *graded*
   (partner sets carry the same kind of structure one level down). §2 axiomatises this as a **graded spectral
   structure (GSS)** of shape n = (n₁ = 0, n₂, …, n_k) (n_j = dimension of level j).
2. Theorem E (§3): for a GSS, every cover by d + 1 parts yields a support complex obeying explicit rules (purity,
   facet size, mod-2 cycle = image of [X], hereditary facet complements, complementarity C, triple rule T3).
   A contradiction among the rules (or with the topology of X) proves b(X) ≥ d + 2.
3. **Budget (Lemma 2 + Theorem P, proved):** index-tightness forces d + 1 = Σ_j (n_j + 1); the point-mass axiom forces C,
   hence n₂ = 0 ⇒ all n_j = 0 (regular-simplex type, any depth), and otherwise 1 ≤ n₂ < n₃ < … with n_j ≤ 2n_{j−1}; for
   n₂ > 0 depth ≥ 4 needs d ≥ 9. Theorem P (thmP.md, strict excess of partner spheres): an index-tight depth-3 shape with
   n₂ = a > 0 is exactly (0, a, 2a), d = 3a + 2.
   **In ℝ⁵–ℝ⁸ the only index-tight GSS shapes are spheres (0,a), finite simplices, (0,1,2) [d = 5] and (0,2,4) [d = 8]:
   the shapes of S^a, ℝP², ℂP²** (candidates; existence beyond these examples is not claimed).
4. **Census (certified, shapes_sat.py):** every GSS shape with d ≤ 8 has a satisfiable rule system (robust: the encoder's
   extra predicates only shrink the solution set). At d = 9 the shape (0,1,2,3) is UNSAT under F0–F3, C and T3 (DRAT,
   drat-trim VERIFIED); T3 holds for ℝP³ (common perpendiculars), so this is the cited source's Thm 6.5; for other (0,1,2,3)-GSS T3
   needs the common-triple property. ((0,3,4), SAT, is excluded by Theorem P.)
5. **Forced complexes (certified, enum_topo.py; forced by the derived rules F0–F3 and C):** (0,1,2) → ℝP²₆ only;
   (0,2,4) → ℂP²₉ only ((0,2,3) → K₈, moot); manifold_check.py: |ℝP²₆| ≅ ℝP², |ℂP²₉| ≃ ℂP².
   The degree rule f_*[X] = Σ facets then needs a class u with u² ≠ 0 (u ∈ H¹ resp. H²).
6. **Theorem P (thmP.md):** in an index-tight depth-3 GSS with n₂ > 0, partner sets of partners meet transversally at
   the third vertex, so u = PD[R(x)] has u² ≠ 0: exactly the class the degree rule needs. The templates T1 (orientable (0,1,2) in ℝ⁵) and
   T2 ((0,2,4) with v₂ = 0 in ℝ⁸) cannot occur. (Theorem O, thmO.md, is an independent proof of T1.)
7. **Barrier Q7-E (§8):** for d ≤ 8 and every index-tight GSS, Theorem E's support-complex predicates (on an abstract K)
   are satisfiable, and wherever F2 applies (n_k ≥ 1) the standalone degree condition (some g: X → |K| with
   g_*[X]₂ = Σ facets) holds: degree-one collapse for spheres, u² ≠ 0 for (0,1,2), (0,2,4). the cited source's contradiction
   (the predicates are UNSAT) has no analogue in ℝ⁵–ℝ⁸. Not covered: arguments coupling one admissible map on X and on the
   partner sets beyond these predicates. Conditional remark in §8 on predicates valid on a whole shape class.

## 1. Setting (any compact X)
X ⊂ ℝ^d compact, D = diam X > 0, R = {(x,y) : |x−y| = D}, R(x) = {y : (x,y) ∈ R}. A cover by m sets of diameter < D gives
a continuous **admissible** f: X → Δ^{m−1} (f_i ≥ 0, Σf_i = 1, S(x) ∩ S(y) = ∅ for x R y, S(x) = {i : f_i(x) > 0}),
smooth if X is a smooth manifold (external Lemma 2.4; partition of unity). Support complex K(f) = {I : I ⊆ S(x) for some x}.
M(X) = measure box space, Φ_f(μ⁺,μ⁻) = ∫f dμ⁺ − ∫f dμ⁻ ∈ Σ_m (ℓ¹ sphere), odd, ‖Φ_f‖₁ = 1, and the exact-support
property {i : Φ_f(μ)_i > 0} = ∪_{x ∈ supp μ⁺} S(x) (Lemma T(a), agents/n8/lemma_T.md). For closed Y ⊆ X, M(Y) ⊆ M(X).

## 2. Graded spectral structures (definition)
A **GSS of depth k, shape (n₁,…,n_k), index i** on a closed Y ⊆ X (relation R restricted to Y; R_Y(y) = R(y) ∩ Y):
- k = 1: Y = {p}; n₁ = 0; i = 0; Σ_Y = S⁰, σ_Y(±1) = (δ_p, 0), (0, δ_p).
- k ≥ 2:
  - (G1) Y is a closed C^∞ submanifold of ℝ^d of dimension n_k (possibly disconnected; finite if n_k = 0).
  - (G2) Each R_Y(y) is a closed C^∞ submanifold of Y carrying a GSS of depth k−1, shape (n₁,…,n_{k−1}), index i′
    (C^∞ so that restrictions of smooth admissible maps stay smooth for Sard; review 2026-12-02).
    The incidence F_Y = {(y,z) : z ∈ R_Y(y)} ⊆ Y × Y is a closed C¹ submanifold and both projections F_Y → Y are
    C¹ fibre bundles. E = {(y,z) : z ∈ Σ_{R_Y(y)}} is a smooth S^{i′}-bundle over Y with fibrewise antipodal map, and
    (y,z) ↦ σ_{R_Y(y)}(z) ∈ M(Y) is continuous on E (weak*; review 2026-12-02).
  - (G3) i = 1 + n_k + i′, and σ_Y: Σ_Y → M(Y) is odd and continuous, Σ_Y an i-sphere with antipodal involution.
  - (G4) Rank-one stratum. E⁻ = {(y,z) ∈ E : σ_{R_Y(y)}(z) = (0, ν_z)}; E° = interior of E⁻ in E. There is a continuous
    injection ι: (0,1) × E⁻ → Σ_Y with σ_Y(ι(λ,y,z)) = (λδ_y, (1−λ)ν_z), whose image is exactly
    {s : σ_Y(s)⁺ = λδ_y, 0 < λ < 1}. On (0,1) × E°, ι is a diffeomorphism onto an open set; (y,z) ↦ ∫g dν_z is smooth on
    E° for smooth g. For k ≥ 3 every fibre E⁻_y contains some z with ν_z not a point mass.
  - (G5) Point mass. If σ_Y(s) = (μ⁺, μ⁻), μ⁺ ≠ 0 and supp μ⁺ ∩ R_Y(y₀) = ∅ for some y₀ ∈ Y, then μ⁺ is a point mass.
  - (G6) Kernel. If (y,z) ∈ E⁻ ∖ E°, some point of R_Y(y) is diametral to every point of supp ν_z.
  - (G7) Chart triviality. For each y₀, E|_{Y ∖ R_Y(y₀)} ≅ (Y ∖ R_Y(y₀)) × S^{i′} smoothly, respecting the involution.

**Example (the cited source §3–4).** J = Sym_k(ℝ) (verified by the cited source §3–4), and by the same invariant-sphere proofs Herm_k(ℂ),
Herm_k(ℍ) (not re-checked here); spin factors are the rank-2 case, shape (0,a); the exceptional Herm₃(𝕆) is not claimed;
non-simple algebras such as ℝ ⊕ Sym₂(ℝ) violate (G1). Y = primitive idempotents, trace metric,
Σ_Y = {A ∈ J : tr|A| = 1}, σ_Y(A) = (ν_{A⁺}, ν_{A⁻}) with ν_Q the measure of external (3.1) (∫ f dν_Q = E_V(Q); its support
is every primitive idempotent below the range of Q, (3.2) — not only eigenprojectors, which (G5) needs); R(x) = idempotents of the Peirce
0-space of x; E⁻ = {B ≤ 0 on x^⊥}, E° = {B < 0}; (G5) = "a positive spectral subspace of dimension ≥ 2 meets every
hyperplane x₀^⊥"; (G6) = kernel line; (G7) = affine-chart trivialisation. Shapes: (0, δ, 2δ, …, (k−1)δ), δ = 1, 2, 4.
ℝP³ ⊂ ℝ⁹ is (0,1,2,3); ℝP² ⊂ ℝ⁵ is (0,1,2); ℂP² ⊂ ℝ⁸ is (0,2,4); S^a ⊂ ℝ^{a+1} is (0,a); the regular simplex is (0,…,0).

Index tightness: by Lemma T, i ≤ d whenever Y ⊆ X ⊂ ℝ^d. The mechanism can only reach b ≥ i + 2, so a counterexample in ℝ^d
needs **i = d**, i.e. **d + 1 = m := Σ_{j=1}^k (n_j + 1)** (unwinding (G3): i_j = 1 + n_j + i_{j−1}, i₁ = 0). All dimension
statements below assume this index tightness.

## 3. Theorem E (equality consequences) — proved, by the cited source's proofs with (G1)–(G7) in place of Jordan facts
Let X carry a GSS of depth k ≥ 2, shape n, index i, and let f: X → Δ^{M−1} be admissible.
- (a) M ≥ i + 1.  *Proof.* Φ_f∘σ_X: S^i → Σ_M ≅ S^{M−1} is odd (Borsuk–Ulam). [Prop 4.1]
- (b) Let M = i + 1 and f smooth. Then F := Φ_f∘σ_X has odd degree and is onto [Prop 4.1], and:
  - (F0) every label is a vertex of K (F onto: the orthant with only label j positive is hit); every maximal face (facet)
    has exactly n_k + 1 labels; every face lies in a facet.
  - (F2) if n_k ≥ 1: f_*[X] = Σ_{facets} I in H_{n_k}(|K|; F₂), each facet with coefficient 1; so every n_k-subset lies in
    an even number of facets.
  - (F3) for a facet I with witness x (S(x) = I): f|R(x) uses exactly the labels J = [M] ∖ I, |J| = i′ + 1, and its
    support complex K_x ⊆ K|_J obeys (F0)–(F3), (C), (T3) at depth k − 1 (equality case one level down).
  - (C) if k ≥ 3: no two faces of K have union [M].
  - (T3) if k ≥ 4 and every three points of X have a common partner: no three faces of K have union [M].
- (c) If k ≥ 3, any two points of X have a common partner (so (C) always applies).

*Proof of (b).* Fix a facet I with witness x₀, J = [M] ∖ I, a = |J|, s = |I|, h = i′ + 1.
1. R(x₀) uses only J (admissibility) and f|R(x₀) is admissible on the depth-(k−1) GSS R(x₀) (smooth by (G2)), so a ≥ h by (a);
   s ≤ M − h = n_k + 1. [(4.1)]
2. U_I = {x : f_I > 0} is open, S = I on U_I (maximality), U_I ∩ R(x₀) = ∅. Regular value r ∈ Δ̊_I of f_I (Sard);
   L = f_I^{−1}(r) = f^{−1}(r̃) compact smooth, dim L = n_k − s + 1.
3. For x ∈ U_I, f|R(x) uses only J; G_x := Φ_f∘σ_{R(x)}: S^{i′} → Σ_a odd. By (G7) the bundle M_L = E|_L ≅ L × S^{h−1};
   dim M_L = a − 1.
4. g := a regular value of G = (x,z) ↦ G_x(z) in the open negative orthant of Σ_a (Sard; G is smooth on G^{−1}(negative
   orthant): there all J labels are used by ν_z, so by (G6) z ∈ E° — a kernel point would need a J label disjoint from all
   of them — and (G4) gives smoothness). [external p. 10 "It has no kernel either"]
5. y = (λr, (1−λ)g). A preimage s of y has σ(s)⁺ using only I, hence avoiding R(x₀); by (G5) σ(s)⁺ = λδ_x; S(x) = I so
   x ∈ U_I; by (G4) s = ι(λ,x,z) with F(s) = (λf(x), (1−λ)G_x(z)), so f_I(x) = r, G_x(z) = g; conversely. In the
   coordinates (λ, x, z) of (G4) and (mass, I-block, J-block) of the target, F = (λ, f_I(x), G_x(z)) has invertible
   derivative at every preimage, so Lemma 4.2 gives |G^{−1}(g)| = |F^{−1}(y)| ≡ deg F ≡ 1 (mod 2). [(4.5)–(4.7)]
6. If a > h: Ḡ: L × ℝP^{h−1} → ℝP^{a−1} has Ḡ*w = pr₂*u (oddness + trivialisation of step 3), so Ḡ*(w^{a−1}) = 0 and
   deg₂ Ḡ = 0, while [g] has an odd number of preimages: contradiction. So a = h, s = n_k + 1. [(4.8)]
7. Now dim L = 0 and |L| ≡ 1 (each G_x has odd degree); Lemma 4.2 at r̃ gives coefficient 1 for I in f_*[X]. Every facet
   has size n_k + 1, so f_*[X] = Σ facets and its boundary vanishes. [(4.9)]
8. (F3): |J| = h, so f|R(x₀) is an equality case at depth k − 1 and steps 1–7 apply to it while its depth is ≥ 2; at depth 1
   (a point) the single remaining label is used and the complex is one vertex. K_x ⊆ K|_J by definition.
9. (C): if faces A ∪ B = [M] with witnesses x (S(x) ⊇ A), y (S(y) ⊇ B) had a common partner z, S(z) would miss every
   label. (T3) likewise with three witnesses. [Lemma 5.2, 6.1]

*Proof of (c).* Let x, y ∈ X and z ∈ E⁻_x with ν_z not a point mass ((G4), k ≥ 3). By (G4) and oddness (G3),
σ(−ι(λ,x,z)) = ((1−λ)ν_z, λδ_x), whose positive part is not a point mass. By (G5) its support meets R(y): a point of
supp ν_z ⊆ R(x) lies in R(y). ∎ (A reviewer sketched a derivation of the non-point-mass clause from (G3)–(G5); we keep it
as an axiom.)

Remarks. (i) T3 at level j needs C at level j − 1: three points x₀, y, y′ with y, y′ ∈ R(x₀) have a common partner only
inside R(x₀) ∩ R(y) ∩ R(y′), i.e. a common partner of y, y′ within the depth-(j−1) structure R(x₀). At depth 2 two
distinct points never have a common partner (unique partners), so **T3 never applies at level 3**.
(ii) Strong heredity (external "no additional triangles on C") follows from T3 only together with exact complementarity of
the child system (external Lemma 5.2 for ℝP²₆); it is not imposed separately, and for (0,1,2,3) the solver derives it.

## 4. Lemma 2 (admissible shapes) — proved
For a GSS (levels X_j, j = 1..k):
- (i) C holds at every level j ≥ 3 (Theorem E(c) applied to the sub-GSS X_j).
- (ii) If n_{j−1} = n_j = n ≥ 1 then n_{j−2} = n. Hence positive dimensions strictly increase.
  *Proof.* R(y) (y ∈ X_j) is a closed n-submanifold of the n-manifold X_j, so a union of components; by (G2) it is locally
  constant in y. Let A be a component, B = R(y) for y ∈ A, z ∈ B. Then A ⊆ R(z), and R(z) ∩ B = R_B(z) is the level-(j−2)
  set of the structure B; it is nonempty and, since R(z) and B are unions of components, n-dimensional: n_{j−2} = n.
  Iterating reaches level 2, whose partner sets are points (n₁ = 0 ≠ n). ∎
- (iii) n_j ≤ 2n_{j−1} for j ≥ 3: the map {(z,x,y) : x,y ∈ R(z)} → X_j × X_j (domain: the fibre product of the C¹ bundle
  F_Y with itself (G2), a C¹ manifold of dimension n_j + 2n_{j−1}) is onto by (i); a C¹ map from a lower-dimensional
  manifold has image of measure zero. In particular n₂ = 0 forces all n_j = 0. ∎
- Admissible shapes: all zeros (finite, depth k ⇒ d = k − 1), or (0, n₂, …, n_k), 1 ≤ n₂ < … < n_k, n_j ≤ 2n_{j−1}.
- (iv) **Theorem P (thmP.md):** an index-tight depth-3 shape (0, a, b) with a ≥ 1 has b = 2a.

**Dimension budget.** m = d + 1 = Σ(n_j + 1) ≥ 1 + 2 + … + k = k(k+1)/2 when n₂ ≥ 1. For n₂ ≥ 1, depth 3 needs d ≥ 5, depth 4
needs d ≥ 9 (only (0,1,2,3) at d = 9). Shapes allowed by Lemma 2 and Theorem P with d ≤ 12 (struck: excluded by Theorem P):

| d | shapes (n₂ ≥ 1) |
|---|---|
| every d ≥ 2 | (0, d − 1) |
| 5 | (0,1,2) |
| 7 | ~~(0,2,3)~~ |
| 8 | (0,2,4) |
| 9 | (0,1,2,3), ~~(0,3,4)~~ |
| 10 | (0,1,2,4), ~~(0,3,5)~~ |
| 11 | ~~(0,3,6)~~ (odd a, thmP.md), ~~(0,4,5)~~ |
| 12 | (0,2,3,4), ~~(0,4,6)~~ |

Depth ≥ 4 shapes are not constrained by Theorem P (it needs the top level to be depth 3; sub-levels need not be index-tight
in their affine hulls).

## 5. Census (certified)
shapes_sat.py encodes, per level, (F0)–(F3) (weak heredity: a child complex inside K|_J for every facet), (N) (all
≤ n₂+1-sets are faces; redundant for the three shapes of §6, otherwise imposed, not derived), (C) where Lemma 2 allows it
(2n_{j−1} ≥ n_j), (T3) at levels j ≥ 4 with C at j − 1 and 3n_{j−1} ≥ 2n_j, (T4) analogously (mode T). T3, T4 and N are
*encoder predicates*: T3 is derived only where every three points have a common partner (Theorem E(b); for ℝP³ by the
common-perpendicular lemma), and N is not derived in general. SAT results are robust to them (extra predicates only shrink
the solution set); each UNSAT result below states the predicates it uses. Every SAT model is re-checked by an independent
checker (check_tree). Encoder reviewed 2026-12-02 (rules exact; one bug in the non-derivable mode TX at all-zero levels,
fixed). Results: out/census.jsonl (admissible shapes, m ≤ 10, modes W, N, NC, T, TX); out/census_every.jsonl (all 66
non-decreasing shapes with m ≤ 9, mode T: SAT except (0,2,2), (0,1,2,2); encoder counts only: for shapes violating
Lemma 2(iii) mode T omits C although Theorem E(c) derives it — e.g. (0,0,1) with C is UNSAT, since F0 and F2 force a
4-cycle whose opposite edges violate C; all non-admissible shapes are excluded by Lemma 2(ii)/(iii)); aws/hs_*.jsonl
(m = 11–13):

| shape | d | mode T | note |
|---|---|---|---|
| (0,a), a ≤ 7 | a+1 | SAT | ∂Δ^{a+1} |
| (0,…,0) | — | SAT | discrete |
| (0,1,2) | 5 | SAT | ℝP²₆ |
| (0,2,3) | 7 | SAT | K₈ (shape excluded by Theorem P) |
| (0,2,4) | 8 | SAT | ℂP²₉ |
| (0,1,2,3) | 9 | **UNSAT** | also with N dropped (mode Tn: F0–F3, C, T3): DRAT , drat-trim VERIFIED (core 82,235 of 357,667 clauses, 209 s); T3 holds for ℝP³, so = external Thm 6.5 |
| (0,3,4) | 9 | SAT | shape excluded by Theorem P |
| (0,1,2,4) | 10 | SAT | |
| (0,2,3,4) | 12 | UNSAT with N and T3 imposed (remote, CaDiCaL, 785 s, 15.1 M clauses; no DRAT) | T3 at level 4; its level-3 shape (0,2,3) is excluded by Theorem P when index-tight |
| (0,3,5), (0,3,6), (0,4,5), (0,4,6) | 10–12 | runs stopped | shapes excluded by Theorem P (and odd a ≥ 3) |

Without T3, (0,1,2,3) is SAT: the triple rule (three lines of ℝ⁴ have a common perpendicular) is essential, as in external.
With the non-derivable strengthening X (exact complementarity) some non-admissible shapes become UNSAT; irrelevant.

## 6. Forced complexes and the degree rule (certified, enum_topo.py)
All labelled solutions enumerated with blocking clauses (mode T; identical with N dropped, mode Tn, so the complexes are
forced by the derived rules F0–F3 and C alone; T3 does not arise at depth 3):

| shape | labelled solutions | Aut | complex | Betti F₂ (ℚ if different) | cup pairing on Σ facets |
|---|---|---|---|---|---|
| (0,1,2) | 12 | 60 | ℝP²₆ | 1,1,1 (ℚ: 1,0,0) | a² ≠ 0 (H¹×H¹ = [1]) |
| (0,2,3) | 960 | 42 | K₈, f = (8,28,56,35) | 1,0,3,3 | H¹ = 0 |
| (0,2,4) | 6720 | 54 | ℂP²₉, f = (9,36,84,90,36) | 1,0,1,0,1 | c² ≠ 0 (H²×H² = [1]) |

12 = 6!/60 and 6720 = 9!/54, so each solution set is one isomorphism class (and 960 = 8!/42).
manifold_check.py (certified; out/manifold_*.json): ℝP²₆ is a closed surface with H₁ = ℤ/2 (≅ ℝP²); ℂP²₉ is a closed PL
4-manifold (vertex links → ∂Δ⁴ by replayed bistellar moves) with full 2-skeleton and H_*(;ℤ) = ℤ,0,ℤ,0,ℤ (≃ ℂP² by
Whitehead–Milnor [classical]); K₈ is not a manifold (H̃₂ = H̃₃ = ℤ³).
Degree rule (F2): f: X → |K| with f_*[X] = [Σ facets] ≠ 0.
- (0,1,2): f*a ∈ H¹(X;F₂) has (f*a)² ≠ 0, impossible on an orientable surface (b² = w₁b = 0). So **orientable ⇒ b ≥ 7**.
- (0,2,4): needs c ∈ H²(X;F₂) with c² ≠ 0, i.e. v₂(X) ≠ 0 (Wu). So **v₂(X) = 0 ⇒ b ≥ 10**.
- (0,2,3) (moot by Theorem P): K₈ contains the full 2-skeleton of Δ⁷ (simply connected) and has free homology, so |K₈| ≃ ∨³S² ∨ ∨³S³ and every
  class of H₃ is spherical: every closed 3-manifold maps onto Σ facets (degree-one collapse to S³). No obstruction.
- spheres (0,a): ∂Δ^{a+1}, X → S^a of degree 1 always exists. Simplices: finite sets, nothing to prove.

## 7. Templates (both closed)
- **T1** (ℝ⁵): orientable (0,1,2)-GSS — would give b ≥ 7. **Impossible** (Theorem P; also Theorem O, thmO.md).
- **T2** (ℝ⁸): (0,2,4)-GSS 4-manifold with v₂ = 0 — would give b ≥ 10. **Impossible** (Theorem P: u² = v₂u ≠ 0).
- (0,2,3) in ℝ⁷ (K₈, no degree obstruction anyway): **cannot occur** (Theorem P).

## 8. Barrier (d ≤ 8)
**Theorem Q7-E.** Let X ⊂ ℝ^d, d ≤ 8, carry an index-tight GSS (i = d). Then
- (a) X has the shape (0, d−1) with d ≥ 2 (sphere type), (0,…,0) (finite, simplex type; includes (0,0) at d = 1),
  (0,1,2) (d = 5) or (0,2,4) (d = 8) (Lemma 2, Theorem P);
- (b) Theorem E's support-complex predicates at M = d + 1 labels (F0–F3 and C; T3 does not arise at depth ≤ 3) are
  satisfiable, by a complex unique up to isomorphism: ∂Δ^d for the sphere type, d ≥ 2 (for d − 1 ≥ 1 the only nonzero
  mod-2 (d−1)-cycle in Δ^d is ∂Δ^d, as H_{d−1}(Δ^d) = 0 and there is one d-simplex), the discrete complex on d + 1
  vertices for all-zero shapes (facets are single labels, F0), ℝP²₆, ℂP²₉ (certified census and enumeration);
- (c) for the shapes with n_k ≥ 1, i.e. (0, d−1) with d ≥ 2, (0,1,2), (0,2,4), the standalone degree condition holds:
  some map g: X → |K| has g_*[X]₂ = Σ facets (collapse to S^{d−1} = |∂Δ^d|; thmP.md Consequences with manifold_check.py
  for ℝP²₆, ℂP²₉).
Hence the cited source's contradiction (the predicates are UNSAT, Thm 6.5) has no analogue for d ≤ 8, and for the shapes in (c)
(all shapes where F2 applies) neither has a contradiction between the predicates and the mod-2 cohomology ring of X.
These predicates and the standalone degree condition cannot certify a counterexample for d ≤ 8; whether one exists is not
decided here.
Not covered: arguments that couple one admissible map f on X and on the partner sets R(x) beyond these predicates (that the
same g also realises F3's restrictions is not claimed); sets without an index-tight GSS; non-topological methods.
Conditional remark: (d+1)-part covers exist for ℝP² ⊂ ℝ⁵ (6 parts, NOGO), ℂP² ⊂ ℝ⁸ (9 parts, R045), the regular simplex
(singletons) and round spheres (classical). So every predicate valid on the whole class of shape (0,1,2) is satisfiable
(ℝP² is a member by the cited source's Sym(ℝ) proofs), and the same holds for (0,2,4) and (0,a) provided ℂP² and round spheres are GSS
members (Herm₃(ℂ) and spin-factor cases of §2, not re-checked here).
Status: (a) proved; (b) certified (+ two one-line arguments); (c) proved, with manifold_check.py certified and the
Whitehead–Milnor classification [classical]. Reviewer verdicts in [local file].

## 9. Brief item 3 (other topological invariants)
- **Proved (trivial):** every invariant of free ℤ₂-spaces that is monotone under equivariant maps (ℤ₂-index, coindex,
  Stiefel–Whitney height h(Y) = max{h : w₁^h ≠ 0}, Fadell–Husseini ideal, cohomological index) is, on M(X) and on every
  space mapping equivariantly into M(X) (box complexes, Hom(K₂,·), the external spectral sphere), bounded by its value on
  S^d, because Lemma T(b) gives a ℤ₂-map M(X) → S^d (for the Fadell–Husseini ideal: Index(S^d) ⊆ Index(M(X)), so the
  colouring obstruction it yields is ≤ d + 1; the ideal itself is not a number). So the colouring bounds they give are
  ≤ d + 1. Beating d + 1 needs the finer structure of the test map Φ_f (its orthant/face structure), which is what Theorem E uses.
- **Open:** ℤ_p (p odd) K_p-measure complexes M_p(X) = {(μ₁,…,μ_p) : pairwise diametral supports, Σ|μ_i| = 1}. A cover by
  m parts gives a ℤ_p-map to the free (m−1)-complex [p]^{*m}, so b(X) ≥ ind_{ℤ_p} M_p(X) + 1; barycentres only give
  ind_{ℤ_p} M_p(X) ≤ (p−1)(d+1) − 1, so no cap d is known. For ℝP³ ⊂ ℝ⁹ the natural parameter space of orthogonally
  3-coloured spectral decompositions (orthogonal eigenflag plus normalised weights; not a sphere: at a simple rank-3
  spectrum the missing eigenline can take any of three colours) has dimension ≤ 6 + 3 = 9, so its equivariant map into
  M₃(X) cannot certify ind_{ℤ₃} ≥ 10, and it gives no upper bound on ind_{ℤ₃} M₃(X). These probes do not establish 11.

## 10. Files
- shapes_sat.py — census; `uv run --no-project --with python-sat python Borsuk/agents/eqtop/shapes_sat.py --max-m 10 --modes W,N,NC,T,TX`
- enum_topo.py — enumeration, automorphisms, Betti numbers, cup pairing (`--shape 0,2,4`)
- manifold_check.py — integral homology of K and all links, bistellar PL-sphere certificates (`--shape 0,2,4`)
- out/census.jsonl, out/census_every.jsonl, aws/hs_*.jsonl — results; out/cnf/ (gitignored) — `--dimacs-dir out/cnf`, then
  `[local file] F.cnf F.drat` and `[local file] F.cnf F.drat`
- thmP.md — Lemma C (strict excess) and Theorem P (depth-3 shapes are (0,a,2a); u² ≠ 0)
- thmO.md — Theorem O (independent proof of the orientable (0,1,2) case)
