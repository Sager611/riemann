# Composing gadgets within the dimension budget (agent gadget, 2026-12-02)

Status: J, J′, U, KP-hug, Corollary B, pigeonhole count proved (KP cited); no composition found. Reviewer 1:
GAPS (Γ₈ equivalence → implication, Corollary B details, pigeonhole count, summary scope) — fixed; reviewer 2: no gap in J, J′, Γ₈ implication, KP-hug, U, B, counting; wording gaps (colour qualification, "hence",
table scope, d ≤ 8, numerical exception) — fixed.

## J. Join lemma (proved; generalises R001 L1)
Let A, B ⊂ ℝ^d be nonempty and finite with diam(A ∪ B) ≤ 1 and |a − b| = 1 for all a ∈ A, b ∈ B. Put V_A = span(A − A),
V_B = span(B − B). Then V_A ⟂ V_B, A lies on a sphere of radius r_A about a point o_A in o_A + V_A, B on a sphere of
radius r_B about o_B in o_B + V_B, o_A − o_B ⟂ V_A + V_B, and r_A² + r_B² + |o_A − o_B|² = 1.
Proof. Polarisation: 0 = |a−b|² − |a′−b|² − |a−b′|² + |a′−b′|² = −2⟨a − a′, b − b′⟩. Let o_A be the orthogonal
projection of any b ∈ B to aff A (independent of b, as b − b′ ∈ V_B ⟂ V_A); then |a − o_A|² = 1 − |b − o_A|² is constant
on A. Symmetrically o_B. o_A − o_B = (o_A − b) + (b − o_B) is ⟂ V_A (first term by definition, second in V_B) and
likewise ⟂ V_B; expand |a − b|² = |a − o_A|² + |o_A − o_B|² + |o_B − b|². ∎
Colouring: G[A ∪ B] ⊇ G[A] ∨ G[B], so χ = χ(A) + χ(B).

## SB. The small-cap spherical problem
β(n, r) := max χ(G(Y)) over finite Y ⊂ S^{n−1}(r) ⊂ ℝ^n with diam Y ≤ 1 (G = unit pairs).
Known for r > 1/√2: β(2, r) = 2 (arc), β(3, r) ≤ 3 and β(4, r) ≤ 4 (Kupavskii arXiv:1306.3910; Lemma Λ (C), (D),
agents/graph/notes/D_link_lemma.md). r = 1/√2 is the 90° class (c(4) = 4, Lemma N′). Open for 5 ≤ n ≤ 8 (as far as
our searches found); false for large n at every fixed r > 1/2 (Kupavskii–Raigorodskii arXiv:1010.0383: spherical sets
needing more than n + 1 parts).
**SB(n):** β(n, r) ≤ n for all r > 1/√2. (A finite version of "spherical sets of angular diameter < 90° need only n parts".)

## Proposition J′ (joins reduce the dimension; proved)
Let X ⊂ ℝ^d, diam X = 1, χ(G(X)) ≥ d + 2, be a complete join A ∨ B as in J (a := dim V_A, b := dim V_B, δ := |o_A − o_B|;
a + b + [δ > 0] ≤ d), WLOG r_A ≤ r_B. Then χ(A) + χ(B) ≥ a + b + 2 + [δ > 0], and (a set of diameter < 1 has χ = 1, so a
side with χ ≥ 2 has diameter 1):
- δ > 0: χ(A) ≥ a + 2 or χ(B) ≥ b + 2 — a Borsuk counterexample in ℝ^a or ℝ^b (a, b < d);
- δ = 0, r_B > 1/√2 (> r_A): χ(A) ≥ a + 2 (Borsuk counterexample in ℝ^a) or β(b, r_B) ≥ b + 1 (SB(b) fails);
- δ = 0, r_A = r_B = 1/√2: a 90°-class side with orthogonality χ ≥ dim + 1 (c(n) > n) or a Borsuk counterexample.
Hence no join counterexample has max(a, b) ≤ 3, nor (δ = 0, b ≤ 4, a ≤ 3) (Kupavskii; Borsuk in ℝ³; c(4) = 4).
Instances. Cones over a unit clique K_j: A = K_j (a = j − 1, χ(A) = a + 1, r_A² = (j−1)/(2j)), B in the link sphere
S^{d−j}(ρ_j), ρ_j² = (j+1)/(2j): counterexample ⟺ β(d − j + 1, ρ_j) ≥ d − j + 2; the first open case is B on S⁴ (b = 5,
j = d − 4): ℝ⁵: unit S⁴ (60° caps); ℝ⁶: ρ² = 3/4; ℝ⁷: 2/3; ℝ⁸: 5/8 (78.5° caps). Joins with an odd Reuleaux cycle
on a circle of radius r_A (a = 2, χ = 3): counterexample ⟺ β(d − 2, √(1 − r_A²)) ≥ d − 1.
**Γ₈ is such a join**: Γ₈ = C ∨ (E ∪ W) with C the pentagram (r_A² = (5 − √5)/10, a = 2) and E ∪ W ⊂ Σ_C, a 5-sphere
of radius r_Σ, r_Σ² = (5 + √5)/10 ≈ 0.724, in ℝ⁶ (b = 6). An enlargement of Γ₈ whose new points are all adjacent to all
of C is a counterexample iff its part on Σ_C has χ ≥ 7; so such a composition **implies β(6, r_Σ) ≥ 7** (SB(6) fails at
r_Σ). (Conversely a 7-chromatic set on Σ_C joined with C is a counterexample, but it need not contain E ∪ W.)
The same holds for the whole family Γ_d (gadget.md; Σ_C has radius² r_Σ² = (5 + √5)/10 in ℝ^{d−2} for every d): an
enlargement of Γ_d keeping C saturated is a counterexample iff its part on Σ_C has χ ≥ d − 1, which implies
β(d − 2, r_Σ) ≥ d − 1. **For d = 5, 6 this is impossible (proved):** β(3, r) ≤ 3 and β(4, r) ≤ 4 for r > 1/√2
(Kupavskii; Λ (C), (D)). For d = 7, 8 it needs β(5, r_Σ) ≥ 6, resp. β(6, r_Σ) ≥ 7 (open).

## KP-hug lemma (proved from Kupavskii–Polyanskii)
KP (arXiv:1402.3694, Morić–Pach conjecture): any two K_d's in a diameter graph in ℝ^d share ≥ d − 2 vertices.
Lemma. Let X ⊂ ℝ^d (d ≥ 3) have K_{d+1}-free diameter graph, F ⊂ X a K_{d−1}, and p ≠ p′ ∈ X both adjacent to all of F
(two points on F's circle link). Then every K_d of X contains ≥ d − 2 vertices of F.
Proof. p ≁ p′ (else F ∪ {p, p′} = K_{d+1}), so a K_d Q contains at most one of them, say not p′. F ∪ {p′} is a K_d,
so |Q ∩ F| = |Q ∩ (F ∪ {p′})| ≥ d − 2. ∎

## Lemma U (every K₈ of a composite contains the base E; proved modulo KP)
Let X ⊂ ℝ⁸ have diameter 1 and K₉-free diameter graph, and contain E ∨ C (E a unit K₆, C an odd cycle in E's S² link;
e.g. Γ₈ ⊆ X). Then every K₈ of X contains E.
Proof. Let Q be a K₈, s = |Q ∩ E|. KP: Q shares ≥ 6 vertices with each K₈ E ∪ {c, c′} (cc′ an edge of C), so
s + |Q ∩ {c, c′}| ≥ 6. G[C] is an induced triangle-free cycle (Lemma Λ (C) and K₉-freeness: a chord would create a
second cycle in C's component), and Q ∩ C is a clique of it, so |Q ∩ C| ≤ 2. If s = 5, Q ∩ C would be a vertex cover of
C (≥ 3 vertices); if s ≤ 4, Q ⊇ every edge of C; both are impossible. So s = 6. ∎
Consequence: a second Γ₈-type gadget (E′, C′) in the same composite has E′ = E (each K₈ E′ ∪ {c, c′}, cc′ an edge of
C′, contains E, and their intersection is E′). In any 9-colouring its cycle C′ (in the same S² link) takes the three
colours outside c(E), and its w's again have colours in c(E). If C′ = C, the union of the two gadgets is a join as in
Proposition J′.

## Corollary B (binary-link hypergraph schemes with cone gadgets are impossible; proved modulo KP)
Scheme: points p₁, p₂, … on the circle link of a K_{d−1} F get colours from the 2 colours missing on F; a 3-uniform
relation "not monochromatic" on enough triples (e.g. a Fano plane, not 2-colourable) would be a contradiction.
Claim: if X (K_{d+1}-free, diam 1) contains such F with ≥ 2 link points, then no cone E ∨ C ⊂ X (E a unit K_{d−2}, C an
odd cycle with n_C ≥ 5 vertices in E's S² link) can be covered by unit spheres around link points of F.
Proof. Each edge cc′ of C gives a K_d E ∪ {c, c′}; by KP-hug |(E ∪ {c, c′}) ∩ F| ≥ d − 2. Let s = |E ∩ F|. All of C lies
in N(E), whose unit-pair graph is a triangle-free pseudoforest (Lemma Λ (C) and K_{d+1}-freeness); so the component
containing C has no chord of C, and G[C] is the induced odd cycle.
If s ≤ d − 3, every edge of C meets F, so C ∩ F is a vertex cover of the odd cycle C, of size ≥ 3; but C ∩ F is a clique
of G[C], so ≤ 2. Contradiction.
If s = d − 2, E = F ∖ {f}; then f, C and every link point p of F lie in N(E) (on the S² link of E), and p ~ f. If f ~ c
for some c ∈ C, the link point p covering c gives a triangle f c p — impossible; so f has no neighbour in C, hence f ∉ C,
and no link point lies in C (it would be a neighbour of f in C). The covering edges p–c (≥ n_C of them, distinct from
C's edges), the k edges p_i–f and C's n_C edges give ≥ 2n_C + k edges on n_C + k + 1 vertices of one pseudoforest
component (everything is joined through f): more than allowed for n_C ≥ 2. ∎
Scope: this excludes the cover mechanism with these cones only, not every colour-complete set containing a K_d.

## Other compositions
- Pigeonhole: k-uniform "not monochromatic" relations on all k-subsets of a set S with |S| = (k−1)(#colours) + 1 force a
  contradiction; with one colour-complete Z this means each z ∈ Z is non-adjacent to ≤ k − 1 points of S — the counting
  route (agents/graph/notes/C_counting_route.md, Theorem W). For Γ₈-type triples on Σ_C only the 6 colours of E remain,
  so |S| = 13 would suffice: every e ∈ E non-adjacent to ≤ 2 points of S, hence at most 12 non-adjacencies S × E in
  total (only this direction is used). **Dead by counting (proved; d = 8 below, every d by TSC-Σ (i): a point of Σ_C
  with m − 1 contacts in E attains Σt² = m(m−1)κ², hence μ = 0 and it is the m-th vertex, so |S ∩ E| + 2|S ∖ E| ≤ 2m and
  |S| ≤ 3m/2 < 2m + 1):** let w = a + μg ∈ Σ_C (H := |g|² = (5 + 6√5)/60, t_l := ⟨a, e_l⟩, Σt = 0,
  |a|² = 2Σt²). Contacts: |w − c| = 1 ⟺ |a|² + μ²H − 2μH = 5/12; |w − e_l| ≤ 1 ⟺ t_l ≥ κ := μH − 1/12 (equality ⟺
  contact). Five contacts (all l ≠ j) give t = κ off j, t_j = −5κ, |a|² = 60κ², and then μH(60μH + μ − 12) = 0: either
  μ = 0, κ = −1/12, a = e_j, i.e. w = e_j; or μ = 12/(60H + 1), κ ≈ 0.106 > 0 > −5κ = t_j, violating t_j ≥ κ. Six
  contacts force t ≡ 0, μH = 1/12 and μ = 7: impossible. So each point of S ∖ E misses ≥ 2 vertices of E, each e_j ∈ S
  misses itself, and |S ∩ E| + 2|S ∖ E| ≤ 12 gives |S| ≤ 9 < 13.
- Pair relations: none available from two-sphere covers (tsc.md: TSC-Δ and TSC-Σ proved, other cone covers numerical,
  NVE₃ in ℝ³).
- Equality relations: completions must be topologically loose (thmG.md, Theorem G, G-1).

## Dimension budget (summary)
| composition | where it lives | status |
|---|---|---|
| equality gadgets from tight graphs (Kneser, Schrijver, K_{d+2}) | rank > d needed | dead (Theorem G) |
| virtual edges from two-sphere covers | — | |w₁w₂| ≥ 1: simplex (TSC-Δ) and C-saturating covers (TSC-Σ) proved, other cone covers numerical; ℝ³: no pair gadgets (NVE₃) |
| a second gadget base next to Γ₈ | — | must reuse E (Lemma U, via KP); its w's are E-coloured too |
| Fano/hypergraph schemes in binary links whose relations come from link points' unit spheres covering a cone | circle link of K_{d−1} | dead (Corollary B, via KP) |
| pigeonhole over Γ₈-type triples | Σ_C | dead (counting, proved) |
| enlargements of Γ_d keeping C saturated | S^{d−3}(r_Σ) ⊂ ℝ^{d−2} | dead for d = 5, 6 (Kupavskii); d = 7, 8 would imply β(5, r_Σ) ≥ 6, β(6, r_Σ) ≥ 7 (open) |
| cones over K_j | S^{d−j}(ρ_j) | dead for d − j ≤ 3 (Kupavskii); otherwise ⟺ β(d − j + 1, ρ_j) ≥ d − j + 2 (open for d ≤ 8, n = d − j + 1 ∈ {5, …, d}) |
Net (d ≤ 8): every composition above is dead by proof or reduces to a small-cap spherical problem β(n, r) ≥ n + 1 at a
specific radius r > 1/√2 with 5 ≤ n ≤ d — except the two-sphere covers of cones by points not saturating C, which are
only numerically excluded (TSC-cone) and remain unresolved.
