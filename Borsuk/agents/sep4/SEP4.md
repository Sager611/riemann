# SEP4 — separator + boundary-list extension for FOUR contacts (Open4; agent sep4)

Labels: **proved** (proof here; reviewer verdict in STATUS.md), **certified** (exact/interval computation + script), **numerical**
(float geometry; SAT exact on the float graphs).  Analogue of t4dep's SEP-1c for five contacts (agents/t4dep/o5/SEP.md).

## Setting
Admissible X (Open4 row): finite, diam X ≤ 1, X ⊂ Ω₄ = B̄(0, √r) ∩ ⋂_a B̄(p_a, 1), contacts p_0..p_3 ∈ X on S(0, √r), affinely
independent, 0 = Σ λ_a p_a (λ_a > 0, Σ λ_a = 1), no 3-contact representation, 3/10 ≤ r < 0.365 (Lean Open4(365/1000) below T4P).
The contacts span a 3-space V; N is the unit normal of V (the fourth direction is free).  G_T(X): pairs at distance ≥ T.
**T = 0.99 fixed** (0.97, 0.95 robustness checks only; no tuning).  κ₀ := (T² − 2r)/2 > 0 on the row (≥ 0.1250).

## Rule SEP4c(δ = 1/2)
Contacts closer than δ (transitively) form a cluster; cluster k gets anchored colour k, the colours ≥ #clusters are FREE (≥ 1 free
colour since there are only four contacts).  Contacts get their cluster's colour.  A non-contact x gets
  L(x) = FREE ∪ {k : no contact of cluster k is at distance ≥ T from x}.
SEP4c colours X iff G_T(X) − contacts has a proper L-colouring.  **SEP4-1** = singleton clusters (δ = 0): contact p_a gets colour a,
colour 4 is free, L(x) = {4} ∪ {a : |x − p_a| < T}.  Equivalent form of SEP4-1: a 5-colouring of G_T(X) in which the four contacts get
four distinct colours ("X splits into 5 parts of near-diameter < T, parts 0..3 containing p_0..p_3, part 4 free").
No fan, power diagram or landscape representation is imposed; the colouring is chosen per set.

## Bridge to compact sets (closed, conditional on Lemma SEP4)
**Lemma SEP4 (proof target):** SEP4c(1/2) colours every admissible X of the row at T = 0.99.
Lemma SEP4 ⇒ Open4Fin(365/1000, 1/100) (every monochromatic pair < 0.99) ⇒ Open4(365/1000) by `open4_of_fin`
(agents/crux3/lean/FiniteMargin.lean, standard axioms) — no further obligation.  A rule proved only for finite sets at one uniform
T needs nothing else.  (X may contain further points of S(0, √r); SEP4 uses any one 4-contact representation.)

## Proved structure lemmas (four contacts; T < 1, r < T²/2 unless stated)
**(W) weighted identity.** Σ_a λ_a |x − p_a|² = |x|² + r for every x.  (Expand; Σ λ_a p_a = 0, Σ λ_a = 1, |p_a|² = r.)

**S0′ (lists).** For x ∈ B̄(0, √r), (W) gives Σ λ_a |x − p_a|² ≤ 2r < T², so some contact is at distance < T.  Hence in SEP4-1
L(x) ⊇ {4, colour of a nearest contact}, |L(x)| ≥ 2; in SEP4c with k clusters |FREE| = 5 − k ≥ 2 when k ≤ 3, and k = 4 is SEP4-1:
|L(x)| ≥ 2 always.  The far set F(x) = {a : |x − p_a| ≥ T} has weight λ(F(x)) ≤ 2r/T² (< 0.745 on the row). ∎

**S1′ (2-lists are copies of their contact; SEP4-1).** Let x ∈ Ω₄ with |x − p_b| ≥ T for the three b ≠ a (list {4, a}). Then
 (a) λ_a ≥ 1 − 2r/T²   [(W): (1 − λ_a)T² ≤ Σ_{b≠a} λ_b |x − p_b|² ≤ |x|² + r ≤ 2r];
 (b) λ_a ≤ 1 − 2r for EVERY contact of every admissible configuration   [(W) at x = p_a: Σ_{b≠a} λ_b |p_a − p_b|² = 2r, and
     |p_a − p_b| ≤ 1, so 2r ≤ 1 − λ_a];
 (c) |x − p_a|² ≤ (2r − (1 − λ_a)T²)/λ_a ≤ 2r(1 − T²)/λ_a ≤ ρ₁² := 2rT²(1 − T²)/(T² − 2r)   [(W) and |x|² ≤ r, then (b), then (a)].
At T = 0.99, ρ₁² increases with r, so on the row ρ₁ < ρ₁(0.365) = 0.2385977… (ρ₁² = 0.0569288…) < 0.2386.  So every point with list {4, a} lies in
B(p_a, 0.2386); two such points are < 0.4772 < T apart: **the points with the same 2-list form an independent set of G_T**, and an
edge never joins two points of the same 2-list.  2-lists occur only in the window λ_a ∈ [1 − 2r/T², 1 − 2r] (width 2r(1 − T²)/T²
< 0.0149), i.e. when the other three contacts are at weighted-average squared distance ≥ T² from p_a; at most three contacts are that
heavy (4(1 − 2r/T²) > 1). ∎

**S2′ (cliques).** k points pairwise ≥ T inside a ball B̄(c, ρ): Σ_{i<j} |x_i − x_j|² = k Σ_i |x_i − g|² ≥ C(k,2) T² (g the centroid)
and Σ_i |x_i − c|² ≥ Σ_i |x_i − g|², so ρ² ≥ (k − 1)T²/(2k).  k = 3: ρ² ≥ T²/3 (= 0.32670); k = 4: ρ² ≥ 3T²/8 (= 0.367538).
So **G_T(Ω₄) is K₄-free on the whole row** (r < 0.365 < 3T²/8) and **triangle-free for r < T²/3 = 0.32670**. ∎

**S3′ (minimal counterexamples).** SEP4c fails on X ⇔ some induced subgraph of G_T(X) − contacts is not L-colourable.  A vertex-minimal
such H has deg_H(v) ≥ |L(v)| (≥ 2) for every v (else colour H − v and then v), and by Gallai's theorem for list colourings the
vertices with deg_H(v) = |L(v)| induce a Gallai forest (blocks: K₁, K₂, odd cycles, and K₃ only for r ≥ T²/3 by S2′; never K₄). ∎

**S4′ (finite nets, 2ε loss).** As S4 of SEP.md: an ε-net X′ ⊂ X containing the contacts, SEP4-coloured at level T − 2ε, colours X at
level T by nearest net points (lists: |x′ − p_a| < T − 2ε ⇒ |x − p_a| < T; edges: |x − y| ≥ T ⇒ |x′ − y′| ≥ T − 2ε). ∎

**S5′ (polar slab has full lists).** x = v + tN with |v| < κ₀/√r ⇒ |x − p_a|² = |x|² + r − 2⟨v, p_a⟩ < 2r + 2κ₀ = T² for all a:
L(x) = all five colours.  (κ₀/√r = 0.2714 at r = 1/3, 0.2070 at 0.365.) ∎

**S6′ (edges are obtuse).** |x − y| ≥ T, x, y ∈ B̄(0, √r) ⇒ ⟨x, y⟩ ≤ r − T²/2 = −κ₀ < 0 and |x|, |y| ≥ T − √r (> 0.385). ∎

**S7′ (triangles see every contact).** For T²/3 ≤ r < 0.365 (below T²/3 there are no triangles, S2′) and a triangle x₁x₂x₃ of G_T(Ω₄): Σ|x_i|² ≥ T², |g|² ≤ r − T²/3 (g the centroid),
and no contact is at distance ≥ T from all three: otherwise Σ_i ⟨x_i, p_a⟩ ≤ 3(r − T²/2) = −3κ₀ while Σ_i ⟨x_i, p_a⟩ = 3⟨g, p_a⟩
≥ −3√(r − T²/3)·√r, and 3κ₀ > 3√((r − T²/3) r) for T²/3 ≤ r < 0.365 (at 0.365: 0.37515 > 0.35470; κ₀ decreases and (r − T²/3)r increases in r). ∎

**S8′ (NWC sets).** fanwit's admissible sets contacts ∪ S(0, 1 − √r) are SEP4-coloured at every T > 2(1 − √r) (≤ 0.9046 on the row):
the sphere has diameter 2(1 − √r) < T, so G_T has no sphere–sphere edge; contacts keep their anchored colours (proper by S9′), every
point of the sphere gets the free colour 4 (a finite admissible subset inherits this colouring). ∎

**S9′ (clusters are singletons or close pairs; anchoring is proper).** No contact has two other contacts within 1/2: if |p_b − p_a|,
|p_b − p_c| < 1/2 and d is the fourth index, (W) at x = p_b gives 2r = Σ_e λ_e |p_b − p_e|² ≤ (λ_a + λ_c)/4 + λ_d ≤ (1 − λ_d)/4 + λ_d
= 1/4 + 3λ_d/4 ≤ 1/4 + 3(1 − 2r)/4 (S1′(b)), i.e. 2r ≤ 1 − 3r/2, r ≤ 2/7 < 3/10.  So the clusters of SEP4c(1/2) are singletons and
pairs at distance < 1/2 < T: contacts with the same anchored colour are never adjacent in G_T, and contacts of different clusters get
different colours — the anchoring is a proper partial colouring.  Moreover **at most one close pair** exists: two disjoint pairs
{0,1}, {2,3} at distance < 1/2 would give, summing (W) over x = p_0..p_3, 8r = Σ_e λ_e Σ_a |p_a − p_e|² ≤ Σ_e λ_e (1/4 + 1 + 1) = 9/4,
r ≤ 9/32 < 3/10.  So on the row SEP4c(1/2) is either SEP4-1 (four singletons, one free colour) or one merged pair + two singletons
(two free colours). ∎
(Reviewer 13:27 UTC, fresh: (W), S0′, S2′–S6′ CORRECT; S1′ constant typo, S7′ domain, S8′ wording, anchoring gap — fixed above.)

## Why the lemmas cannot close Lemma SEP4 (numerical, core4.py)
List-degeneracy core: delete repeatedly a vertex of H = G_T(X) − contacts with deg_H(v) < |L(v)| (it can be coloured last).  An empty
core would certify SEP4 for X greedily, and S3′ says a minimal counterexample is a core.  On the hardest exact adversaries the core is
almost the whole set at T = 0.99: um_crux4_0900 881 of 886 points (core degrees 5–100; lists of size 3/4/5: 7/190/684),
um_neardeg_0909 1,200/1,206, um_neardeg_0903 375/385, um_reg03_086 552/788; the core is empty on only 13 of the 84 exact sets (1 of 84
at T = 0.95).  At T = 0.99 the anchors constrain little: 77.6 % (um_crux4_0900) to 87.7 % (um_neardeg_0909) of the core points have
FULL lists (they are within T of all four contacts), so on the hard sets SEP4 is essentially unrestricted 5-colouring.  Consequence:
the structure lemmas S0′–S9′ plus Gallai counting cannot prove Lemma SEP4; any proof must be a global argument for dense cores of
minimum degree ≥ 5 with mostly full lists — i.e. it must already prove Open4Fin(1/100) on those sets.

## Remark: open3b's frozen-exterior (PLE) does not transfer directly (proved, elementary)
PLE freezes the slab near the contact plane with the contact-Voronoi colouring.  The four-contact analogue would freeze points near V
(|t| ≤ β) by their nearest contact.  For REGULAR contacts the Voronoi cell of p_a on the circle sphere S_V(0, ρ) is the spherical
triangle with corners −p̂_b (b ≠ a); its angular diameter is 125.26° (corner −p̂_b to the midpoint of the opposite side:
⟨p̂_b, p̂_c + p̂_d⟩/|p̂_c + p̂_d| = −(2/3)/√(4/3) = −1/√3).  So points of one cell at radius ρ ≤ √r with t = 0 reach every distance
up to 2ρ sin 62.63° = 1.7766ρ; as soon as 1.7766√r > T (r > 0.3105 at T = 0.99) one cell contains admissible pairs at every distance in
[T, min(1, 1.7766√r)] (the pair and the contacts form an admissible set; scale ρ slightly below √r for strict interiority).  Hence any
frozen contact-Voronoi slab is improper at T = 0.99 for regular configurations with 0.3105 < r < 0.365 — the frozen part must be
smaller than a slab (e.g. contact neighbourhoods, which reproduces SEP4 with fattened contacts).
