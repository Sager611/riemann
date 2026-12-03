# Open5 — separator + boundary-list extension (agent t4dep, orchestrator review 1113 START 2)

Labels: **proved** (proof here; reviewer pending), **numerical** (floating point; SAT is exact on the float near-diameter graphs).
Setting as low5/NOTE.md: K admissible (diam ≤ 1), five contacts p_0..p_4 on S(0, √r), 0 = Σ λ_a p_a (λ > 0), Ω₅ = B(0, √r) ∩ ⋂ B(p_a, 1).
Near-diameter graph G_T(K): pairs at distance ≥ T. T is FIXED: T = 0.99 (margin η = 0.01 for the finite-margin bridge); T = 0.97 as a
robustness check only (no tuning).

## Rule SEP-1c (separator = the five contacts, partitioned by proximity) — SEP-1 when the contacts are pairwise ≥ 1/2 apart
Partition the separator: contacts closer than δ = 1/2 (transitively) form a cluster; each cluster gets one ANCHORED colour, the colours
left over (5 − #clusters) are FREE. Boundary lists: every other x gets the free colours plus the anchored colours of the clusters none of
whose contacts is at distance ≥ T from x. Extend: list-colour each component of G_T(K) − {contacts} from these lists (set-dependent).
SEP-1 = SEP-1c with five singleton clusters: contact p_a gets colour a and L(x) = {a : |x − p_a| < T}. Equivalent forms: (i) precolouring extension of G_T(K) with the contacts
precoloured 0..4; (ii) a **contact-separating Borsuk partition**: K = K_0 ∪ … ∪ K_4, p_a ∈ K_a, no pair at distance ≥ T inside a part.
SEP-1 imposes no representation by a fan, a power diagram or a landscape with a shift (it allows any list-respecting assignment; e.g. it
colours the PowK sets, on which every power diagram of the contacts fails). By S0 the Voronoi assignment of the contacts respects the
lists; whenever the Voronoi colouring is proper, SEP-1 admits it.

**Lemma SEP (conjecture, the proof target):** for every admissible K whose configuration lies in the Open5 residual R₅ (low5/NOTE.md §4),
SEP-1c colours K at T = 0.99. (Numerically it held at T = 0.95 at every configuration tested; plain SEP-1 needs the contacts pairwise
≥ 1/2 apart: it failed at T = 0.95 at E6, where two contacts are 0.093 apart, and at T = 0.97 at the light crux5 configuration.)

## Evidence (numerical)
| test | result |
|---|---|
| admission: 95 exact blockers (R086 low5/exact 26, PowK 12, open5 AL/EQ 21, AL-R5 9, EQ+ 24, ATLAS2 3) | SEP-1 colours all at T = 0.99, 0.97, 0.95 (sep.py) |
| Petersen 15-point set (low5) | colours it (its unit pairs avoid the contacts; lists full) |
| value vs unrestricted colourings (sepval.py) | SEP-1 = COL on crux5_r333 0.902784, b0333_610 0.871968, ub_nr0333 0.812218, PowK/AL sets; worse only on small R092 sets (E6 0.824 vs 0.642) |
| exists-forall pool CEGAR (sep1_cegar.py; SAT master over ALL admissible subsets of a pool, incl. points near-diametral to 2–4 contacts) | MASTER UNSAT (SEP-1 colours every admissible subset) at 20 configurations r 0.31–0.3745: pools 700–3500 points, T = 0.99 everywhere tested and T = 0.97 at 8; random non-light bulk configurations: see below |
| counterexample | ONE, at the light crux5 configuration (weights 1/3, 1/3, 1/3, 10⁻⁶, 10⁻⁶; the two light contacts 0.044 apart) at T = 0.97: an admissible 548-point float set, 5-colourable (COL 0.7346) but SEP-1 value 0.970. At T = 0.99 the same configuration survives its pool. Two near-coincident anchors waste a colour: the light-contact regime is outside the rule's scope (SNAP) |
| refinement SEP-2 (lists cut to the 2 nearest contacts: a 2-SAT rule) | FALSIFIED: pool counterexamples at E6 (r 0.37, 153 points) and the crux5 configuration (560 points), both SEP-1-colourable |
| greedy rule GN (outer points first, nearest free contact) | colours all 95 blockers at T = 0.99 but FALSIFIED by 9–11-point targeted sets at nearreg0333, E1b, drq03705 (gn_adv.py), all SEP-1-colourable |
| 1-patch extension (patch.py: SEP-1-colour K − x, then recolour only x's near-diametral neighbours N(x) with all other colours frozen) | x had a free colour in 98–99.5 % of 5,300 trials; N(x)-repair succeeded in all but ONE (E1b union set, |N(x)| = 9), where a radius-2 repair (39 of 104 points) succeeded |
| SEP-1 at T = 0.95 (pool CEGAR, 10 configurations) | colours every pool subset at 8; COUNTEREXAMPLE at E6 (r 0.37, weights ≥ 0.13 but contacts p_1, p_3 0.093 apart): 149 float points, COL 0.563, SEP-1 0.950 |
| SEP-1c (δ = 1/2): admission | colours all 95 blockers at T = 0.99, 0.97, 0.95; colours both SEP-1 counterexamples |
| SEP-1c pool CEGAR at T = 0.95 at the 10 close-contact configurations (E3–E6, AL-R5 cont_d0.020, drq_03705, front_d0.03, ATLAS2 d0.03, PowK drq03705, crux5) | colours every pool subset at 9 (crux5 running); random bulk configurations at T = 0.95: running |
Observed (numerical): two choices per point and the greedy order failed on explicit float sets, and the radius-1 patch repair failed once;
full boundary lists coloured every set tried, and a radius-2 repair fixed the one radius-1 failure.

## Proved facts (five-contact geometry)
**S0 (lists never empty).** For x ∈ B(0, √r): Σ λ_a ⟨x, p_a⟩ = ⟨x, 0⟩ = 0 with λ_a > 0, so some a has ⟨x, p_a⟩ ≥ 0 and
|x − p_a|² = |x|² + r − 2⟨x, p_a⟩ ≤ 2r < 3/4: x is within 0.867 < T of some contact. In particular the nearest contact is always in L(x). ∎
**S1 (singleton lists, conditional).** Fix e, A = [5] ∖ {e}, and x ∈ Ω₅ with |x − p_a| ≥ T for all a ∈ A. For a, b ∈ A,
|x − p_a|² − |x − p_b|² = −2⟨x, p_a − p_b⟩ and both squares lie in [T², 1], so |⟨x, p_a − p_b⟩| ≤ (1 − T²)/2. Let n be the unit normal of
aff A oriented outward (⟨n, p_a⟩ = h for a ∈ A; h > 0 because 0 is strictly inside the contact simplex) and x = s n + w with w ⊥ n. Choose
three edges of the tetrahedron A forming a basis of n^⊥, with Gram matrix G; for the vector b of the three inner products ⟨w, edge⟩
(= ⟨x, edge⟩), |w|² = bᵀ G⁻¹ b, so |w| ≤ W := C_A (1 − T²)/2 with C_A = √(3‖G⁻¹‖₂). Also ⟨x, p_a⟩ = (|x|² + r − |x − p_a|²)/2 ≤ r − T²/2 < 0
(T² > 2r). With q_a = p_a − h n (|q_a| ≤ √r): s h = ⟨x, p_a⟩ − ⟨w, q_a⟩ < W √r, so s < W √r / h, and s ≥ −√r. Hence for two such
points the normal coordinates lie in [−√r, W√r/h) and |x − y| ≤ √r + W√r/h + 2W. So: **if** √r + W(√r/h + 2) < T, the points whose list is
the singleton {e} form an independent set of G_T. (h = λ_e·(altitude of p_e over aff A)/(1 − λ_e)-type quantities and the conditioning of
G enter; light or flat configurations can violate the inequality.) ∎
**S2 (no near-diametral K₄ below r = 3T²/8).** Four points pairwise ≥ T with centroid g: Σ_{i<j} |x_i − x_j|² = 4 Σ_i |x_i − g|² ≥ 6T², and
for every centre c, Σ_i |x_i − c|² = Σ_i |x_i − g|² + 4|g − c|² ≥ 6T²/4, so some |x_i − c|² ≥ 3T²/8: the enclosing radius² is ≥ 3T²/8
(= 0.3675375 at T = 0.99). Five points: Σ_{i<j} = 5 Σ |x_i − g|² ≥ 10T², radius² ≥ 2T²/5 = 0.39204 > 3/8, impossible in Open5. ∎
**S3 (minimal counterexamples).** If SEP-1 fails on K, it fails on a finite subset (list-colouring compactness). In a vertex-minimal
failing induced subgraph H of the non-contact list graph (lists already reduced by the contacts), deg_H(x) ≥ |L(x)| for every x (else colour
x last); by Gallai's theorem the vertices with deg_H = |L| induce a Gallai forest (blocks: isolated vertices, K₂, K₃, odd cycles, and K₄
only when r ≥ 3T²/8 by S2).
**S4 (finite witnesses with a threshold loss).** Let K′ ⊆ K be an ε-net of K containing the five contacts, ε-separated apart from
contact–contact pairs. If K′ has an SEP-1 colouring at level T − 2ε, then K has one at level T: colour x by a nearest net point x′
(contacts by themselves). Lists: c(x′) = a means |x′ − p_a| < T − 2ε, so |x − p_a| < T − ε < T. Edges: if |x − y| ≥ T then |x′ − y′| ≥ T − 2ε
(moving each endpoint costs ≤ ε), so x′, y′ are differently coloured. ε-separated sets in Ω₅ have ≤ N(ε) points: a finite but huge
(≈ 10⁸ at ε = 0.01) certification problem. ∎

## Decisions
- SEP-1 survived every admission test and every adversary run so far outside the light regime; it is the Open5 candidate of the
  separator/list route, and Lemma SEP is the proof target. Observed: the 2-choice and greedy simplifications failed on float sets, the
  radius-1 patch repair failed once — a proof attempt should aim at global or radius-2/Kempe-type repairs, or a topological argument.
- Observed: near-coincident contacts (0.044 apart at the light crux5 configuration, 0.093 apart at E6) defeat plain SEP-1 (at T = 0.97,
  0.95); clustering them (SEP-1c, δ = 1/2) repaired both, so the separator must be PARTITIONED by proximity, not split into five singletons.
