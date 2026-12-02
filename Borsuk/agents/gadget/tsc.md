# Two-sphere covers (TSC): the canonical virtual-edge gadget gives no short virtual edge (agent gadget, 2026-12-02)

Review: reviewer 1 GAPS: α definition, ℝ³ remark too weak (its argument adopted as NVE₃), τ ≤ min,
numerical wording — fixed. Reviewer 2 GAPS: distinctness in NVE₃, a redundant clause, the 12H − 1 value,
hypotheses and scope of TSC-Σ, numerical wording — fixed.

## Gadget lemma (proved, elementary)
Let X be finite with diam X ≤ 1, w₁, w₂ ∈ X nonadjacent, and Z := N(w₁) ∪ N(w₂). If every (d+1)-colouring of
X ∖ {w₁, w₂} uses all d + 1 colours on Z, then every (d+1)-colouring of X has c(w₁) ≠ c(w₂) (a *virtual edge*).
Proof: c(w₁) = c(w₂) = κ would force κ ∉ c(Z). ∎ Conversely every virtual edge is of this form (Z is colour-complete
in every colouring of X ∖ {w₁, w₂}, else colour w₁ = w₂ with a missing colour). The canonical instance: Z itself
(d+1)-chromatic, e.g. a unit simplex K_{d+1} or a cone E ∪ C (E = unit K_{d−2}, C an odd Reuleaux cycle on the S² link
of E), and Z ⊂ S(w₁, 1) ∪ S(w₂, 1) ("two-sphere cover"). A virtual edge is useful only if |w₁w₂| < 1.

## Lemma TSC-Δ (proved): two-sphere covers of a unit simplex
Let Δ = {v₁, …, v_n} ⊂ ℝ^d, n = d + 1, be a regular simplex of edge 1, and w₁, w₂ ∈ ℝ^d with |w_i − v_j| ≤ 1 for
all i, j and {v_j} ⊆ S(w₁, 1) ∪ S(w₂, 1). With barycentric coordinates λ(w_i) w.r.t. Δ put α_i := (|λ(w_i)|² − 1)/2
(= min_j λ_j(w_i): each w_i has a contact, because the only point equidistant from all of Δ is its circumcentre, at
distance √((n−1)/(2n)) < 1). Then
  |w₁ − w₂|² = 1 + n α₁ α₂ ≥ 1,
with α_i ≤ 0, and equality iff w₁ or w₂ is a vertex of Δ. Hence in a set of diameter 1 two points whose unit spheres
cover a unit regular d-simplex are at distance exactly 1 and one of them is a vertex of the simplex.
Proof. Realise v_j = ê_j/√2 ∈ ℝⁿ, w = Σ λ_j v_j (Σ λ_j = 1). Then |w − v_j|² = (|λ|² − 2λ_j + 1)/2 and
|w − w′|² = |λ − λ′|²/2. Put α := (|λ|² − 1)/2. |w − v_j| ≤ 1 ⟺ λ_j ≥ α, with equality iff |w − v_j| = 1. If α > 0
then λ > 0, so |λ|² ≤ max λ · Σ λ ≤ 1, i.e. α ≤ 0, contradiction; so α ≤ 0, and α = 0 iff |λ| = 1 with λ ≥ 0, i.e.
λ = ê_j (w = v_j). Let λ, λ′ belong to w₁, w₂ (α, α′). The cover says: for every j, λ_j = α or λ′_j = α′. Hence
  0 = Σ_j (λ_j − α)(λ′_j − α′) = ⟨λ, λ′⟩ − α′ − α + n α α′,
and |w₁ − w₂|² = (|λ|² + |λ′|² − 2⟨λ, λ′⟩)/2 = (2α + 1 + 2α′ + 1 − 2α − 2α′ + 2nαα′)/2 = 1 + nαα′. As α, α′ ≤ 0 the
product is ≥ 0, and it vanishes iff α = 0 or α′ = 0. ∎
**Corollary NVE₃ (proved): in ℝ³ no pair is forced.** Let X ⊂ ℝ³ be finite, diam X = 1 (G(X) is 4-colourable: Borsuk
in ℝ³), and u ≠ v ∈ X with |uv| < 1. Then (a) some proper 4-colouring has c(u) = c(v), and (b) some proper 4-colouring
has c(u) ≠ c(v).
(a) [reviewer's argument] Otherwise identify u, v: the quotient is not 4-colourable, so it contains a 5-critical H
through the merged vertex; H (n vertices, minimum degree ≥ 4) has ≥ 2n edges; lifted to X it lives on n + 1 points of
diameter ≤ 1, so it has ≤ 2(n + 1) − 2 = 2n edges (Vázsonyi; Grünbaum–Heppes–Straszewicz). Hence H is 4-regular and
5-critical, so H = K₅ (Brooks), i.e. u, v cover the unit tetrahedron H − w by their unit spheres: TSC-Δ gives |uv| ≥ 1.
(b) Otherwise F = G(X) + uv is not 4-colourable; a 5-critical F′ ⊆ F contains uv, has ≥ 2|F′| edges, and F′ − uv
(≥ 2|F′| − 1 > 2|F′| − 2 edges on |F′| points) violates Vázsonyi. ∎
So in ℝ³ no pair of distinct non-adjacent points is forced monochromatic or bichromatic; pair gadgets can only start in
ℝ⁴, where Vázsonyi fails (Lenz configurations).

## Reduction for cones (proved): TSC for E ∪ C ⟺ an inequality on the link
ℝ^d = U ⊕ F, U = ℝ^{m−1}, F = ℝ³; E = {e_1..e_m} unit regular simplex in U centred at 0 (m = d − 2, R² = (m−1)/(2m));
C ⊂ S(0, ρ) ⊂ F with ρ² = 1 − R² = (m+1)/(2m) (the S² link of E). Write w = (a, f), N := |w|², t_j := ⟨a, e_j⟩
(Σ_j t_j = 0, |a|² = 2Σ t_j²). Then |w − e_j| ≤ 1 ⟺ t_j ≥ κ := (N − ρ²)/2 (equality ⟺ contact) and
|w − c| ≤ 1 ⟺ ⟨f, c⟩ ≥ τ := (N − R²)/2 = κ + 1/(2m) (equality ⟺ contact); κ ≤ 0 (mean of t is 0). So
κ ≤ min_j t_j and τ ≤ min_C ⟨f, ·⟩, with equality iff w has an E-contact, resp. a C-contact.
For a two-sphere cover (w_i = (a_i, f_i), κ_i, τ_i), the E-part of the cover gives Σ_j (t_j − κ₁)(t′_j − κ₂) = 0, i.e.
⟨a₁, a₂⟩ = 2Σ t_j t′_j = −2mκ₁κ₂, and with N_i = 2κ_i + ρ²:
  |w₁ − w₂|² = 2ρ² + 2κ₁ + 2κ₂ + 4mκ₁κ₂ − 2⟨f₁, f₂⟩ = 1 + 2(2m τ₁ τ₂ − ⟨f₁, f₂⟩).
So **|w₁w₂| ≥ 1 ⟺ ⟨f₁, f₂⟩ ≤ 2m τ₁τ₂**, where τ_i = (N_i − R²)/2 ≤ min_C ⟨f_i, ·⟩ (equality iff w_i has a C-contact;
C₁ ∪ C₂ = C, C_i the contacts), subject to
|f_i|² = N_i − |a_i|² ≤ 2τ_i − 1/m + ρ² − 2κ_i² m k_i/(m − k_i) (k_i = number of E-contacts of w_i, k_i < m), or
a_i = 0, τ_i = 1/(2m), |f_i| = ρ when k_i = m.
(For a full simplex the analogous quantity is an identity: 2(2mτ₁τ₂ − ⟨f₁, f₂⟩) is replaced by nα₁α₂ ≥ 0.)

## Lemma TSC-Σ (proved): covers by points that saturate a cocircular cycle
Setting: E = unit regular K_m in U (centred; R² = (m−1)/(2m)), m ≥ 2, and C an odd cycle of unit chords lying on a circle
of radius r_C < 1/√2 inside the S² link of E (radius² ρ² = (m+1)/(2m)), with centre g (H := |g|² = ρ² − r_C²); e.g. the
regular pentagram of Γ₈ (m = 6, H = (5 + 6√5)/60). Σ_C := points at distance 1 from all of C
= {a + μg : a ∈ U, |a|² = R² + 2μH − μ²H}.
(i) For w = a + μg ∈ Σ_C within distance 1 of every vertex of E put t_l = ⟨a, e_l⟩ (Σt = 0, |a|² = 2Σt²); then
|w − e_l| ≤ 1 ⟺ t_l ≥ κ := μH − 1/(2m) (equality ⟺ contact), so κ ≤ 0. On the simplex {t ≥ κ, Σt = 0} ⊂ ℝ^m,
Σt² ≤ m(m−1)κ² (value at its vertices), hence R² + 2μH − μ²H ≤ 2m(m−1)(μH − 1/(2m))², i.e.
μH·(2m − μ(1 + 2m(m−1)H)) ≤ 0. As μH ≤ 1/(2m) < 2mH/(1 + 2m(m−1)H) (⟺ 2m(m+1)H > 1, true since
H > ρ² − 1/2 = 1/(2m)), this forces **μ ≤ 0, with μ = 0 iff w is a vertex of E** (equality needs t at a vertex of the
simplex, i.e. the inner products of a vertex of E).
(ii) If u = a + μg and v = a′ + μ′g in Σ_C are both within distance 1 of every vertex of E and every vertex of E is a
contact of u or of v, then Σ_l (t_l − κ)(t′_l − κ′) = 0 gives ⟨a, a′⟩ = −2mκκ′, and
  |u − v|² = 2R² + 2H(μ + μ′) − 2μμ′H + 4mκκ′ = 1 + 2μμ′H(2mH − 1) ≥ 1   (2mH − 1 = m(1 − 2r_C²) > 0),
with equality iff u or v is a vertex of E. So a virtual edge from two C-saturating points (their lists c(E ∖ E_u),
c(E ∖ E_v) are disjoint in every (d+1)-colouring) is never short. For Γ₈: 2mH − 1 = 12H − 1 = 6√5/5; its w's have
μ ≈ −0.2085 < 0. ∎
This settles every two-sphere cover in which both points saturate C; the remaining cone covers (some w not adjacent
to all of C) are numerical.

## Lemma TSC-cone (numerical): no two-sphere cover of K_{d−2} ∨ C_odd has |w₁w₂| < 1
cover_min.py (penalty warm start + SLSQP with exact constraints, feasibility 1e-9; minimises |w₁w₂| with the w₁w₂
pair unconstrained), d = 8 (m = 6):
- C = C₅ (pentagram), 8 hand patterns + 10 random patterns (E₁/E₂ sizes and C₁/C₂ subsets): in every pattern where a
  feasible point was found the best distance found is 1.000000 (degenerate: a w at a vertex of C or E) or > 1 (1.0011);
  for 13 patterns no feasible point was found.
- C = C₇ (heptagram), 10 random patterns: best distances found 1.0027, 1.0051; no feasible point found for 8.
- d = 5, 6, 7 (prediction written before the run: "no |w₁w₂| < 1 in 10 random patterns per d", stop: 10 patterns ×
  4 starts per d): C₅ 30 patterns + C₇ 6 patterns; every pattern with a feasible point found has best distance 1.0000
  (or 1.0000001); no feasible point found for 9. Prediction held. Total: 74 patterns, d = 5–8.
(Sampled local optimisation: these are distances *found* and patterns with *no feasible point found*, not certified
minima or infeasibility.) Prediction written before (STATUS 16:51): "realisable for d = 8 with |w′w″| < 1" — not
found (numerical). **Conjecture TSC-cone:** for every two-sphere cover of a cone K_m ∨ C_odd (C on the S² link),
|w₁w₂| ≥ 1.

## Consequences for D11
- The canonical virtual-edge gadget (two unit spheres covering a colour-complete clique-cone) never yields a short
  virtual edge: proved for K_{d+1} (TSC-Δ) and for covers of K_m ∨ C by two C-saturating points (TSC-Σ), conjectural
  (numerical, 74 patterns) for the other covers of K_{d−2} ∨ C_odd. In ℝ³ no pair of distinct points is forced equal or
  different (NVE₃, proved).
- Pigeonhole composition (k unit spheres covering a colour-complete Z for every k-subset of a set S of size
  (k−1)(d+1)+1 forces a contradiction) is a special case of the counting route (agents/graph/notes/C_counting_route.md);
  for k = 2 and Z = K_{d+1} it is excluded by TSC-Δ (pairwise distances ≥ 1, i.e. S = K_{d+2}); for cones it is
  excluded only conditionally on TSC-cone.
