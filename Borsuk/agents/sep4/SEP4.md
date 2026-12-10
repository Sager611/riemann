# a research track — separator + boundary-list extension for FOUR contacts (Open4; agent a research track)

Labels: **proved** (proof here; reviewer verdict in [local file]), **certified** (exact/interval computation + script), **numerical**
(float geometry; SAT exact on the float graphs).  Analogue of a research track's SEP-1c for five contacts (agents/t4dep/o5/SEP.md).

## Setting
Admissible X (Open4 row): finite, diam X ≤ 1, X ⊂ Ω₄ = B̄(0, √r) ∩ ⋂_a B̄(p_a, 1), contacts p_0..p_3 ∈ X on S(0, √r), affinely
independent, 0 = Σ λ_a p_a (λ_a > 0, Σ λ_a = 1), no 3-contact representation, 3/10 ≤ r < 0.365 (r ≥ 0.365 is Lean-proved: T4P.T4Rule_365).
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
FULL lists (they are within T of all four contacts), so on these hard sets SEP4 behaves like unrestricted 5-colouring (numerical observation).  Consequence
(scope: greedy list-degeneracy deletion on the tested float graphs): the elimination argument behind S3′ stalls on the hard sets, so
S0′–S9′ plus degeneracy counting do not prove Lemma SEP4; this supports parking the route, it does not rule out every Gallai-type or
structure-only argument.  A proof has to handle dense cores of minimum degree ≥ 5 with mostly full lists.

## Frozen-region (PLE) variant
See PLE4.md: freezing the slab near V by nearest contact with independent polar caps (the four-contact PLE) has a proved reduction
theorem but certified polar-pair counterexamples (r = 1/3, 14 points; r = 8/25, 19 points).  (An earlier remark here claiming that a
regular Voronoi slab is improper was WRONG — its witness pair lay outside Ω₄ — and has been withdrawn; numerically the slab colouring
is proper near the regular configuration, PLE4.md.)

## Evidence (numerical; float geometry, SAT exact on the float graphs)
| test | result |
|---|---|
| admission: 84 exact Open4 sets (crux3 cert/um_*, k6_exact, ub_exact incl. hybrid_rest; r 0.30–0.369) | SEP4-1 and SEP4c colour all at T = 0.99, 0.97, 0.95 (sep4_admit.py, out/admit.jsonl) |
| values on 81 sets (n ≤ 900) | val_SEP4c = val_COL on all 81 (max 0.90303); SEP4-1 worse only when a light contact is 10⁻⁴ from another |
| pool CEGAR T = 0.99, generic pools (shell + far-from-1/2/3-contact points, 2,500) at 40 configurations | MASTER UNSAT or one pool colouring at all 40 |
| pool CEGAR T = 0.99, B95 + 2,500 / band-0.97 + 2,000 (regular 1/3) | UNSAT after 877 / 1,065 colourings |
| pool CEGAR on B95 at T = 0.97 / 0.95 / 0.93 | UNSAT after 1,653 / 2,352 / 4,110 colourings |
| pool CEGAR T = 0.99 on crux3-style boundary samples of ∂Ω₄ (bandpool.py, 2,000–6,600 points) at 23 configurations | 12 UNSAT / pool colouring, 11 no verdict in 30 min (each proposed admissible subset, ~1,500 points, was SEP4-coloured) |
| near three-contact degenerations with a light contact 0.52 / 0.6 / 0.75 from a heavy one (lite_*, r 0.31, 0.33), T = 0.99 and 0.97 | UNSAT / pool colouring at all 16 configurations (both T) |
| 8 random configurations r 0.33–0.365 (rhi_*) with crux3-style band pools | UNSAT / pool colouring at all 8 |
| polar-structure adversary (deep polar caps + slab rims, the structure that kills PLE4; + B95 at 1/3) at r = 0.32, 1/3 (T = 0.99, 0.97), 0.35, 0.3649 | UNSAT (243 colourings at 1/3) or one colouring for the whole pool |
| list-degeneracy cores (core4.py) | nearly the whole hard sets (see above) |
| values on the 3 big sets (bigvals.py, remote) | um_neardeg_0909 0.90949, um_reg03_088 0.88003, um_short0365_088 0.88003: val_SEP4c = val_SEP4-1 = val_COL (so no value loss on any of the 84 tested exact inputs) |
| LOSSINESS search T = 0.93 (sep4_loss.py: master carries an unrestricted 5-colouring; finds X 5-colourable but not SEP4-colourable) | pair configuration (contacts 0.51 apart, clustering boundary) + band pool: MASTER UNSAT (877); lite (light contact 0.52 from a heavy one) + band pool: MASTER UNSAT (1,734) — no loss on these pools; crux4 with um_crux4_0900 + B95: no verdict (time limit, 7,754 rounds) |
Prediction (written before running): SEP4 colours every exact set and every pool subset at non-degenerate configurations — held;
the predicted risk at the three-contact degeneration did not materialise (light contacts are handled; coincident ones by clustering).

## Decision
SEP4c(1/2) is ADMITTED numerically: no failure on any tested set or pool, no value loss on the 84 tested exact inputs (some with
r up to 0.369, beyond the row).  It is not a simplification of Open4 on the tested sets: at T = 0.99 the anchors restrict only the
points in the far caps of the contacts and the hard sets are dense cores with mostly full lists, so Lemma SEP4 was no easier than
5-colourability with margin on every tested set (Lemma SEP4 ⇒ Open4Fin(0.365, 1/100) is the only proved relation).  A proof needs a global argument (topological / capacity) — PARKED with
reopen trigger: a global lemma that uses the anchored lists, or a frozen region with a certified fixed colouring whose patch is
provably list-colourable and which survives the polar pair (PLE4.md: the natural slab version has certified counterexamples at
r = 1/3 and 8/25).
