# Open5 — separator + boundary-list extension (agent t4dep, orchestrator review 1113 START 2)

Labels: **proved** (proof here; reviewer pending), **numerical** (floating point; SAT is exact on the float near-diameter graphs).
Setting as low5/NOTE.md: K admissible (diam ≤ 1), five contacts p_0..p_4 on S(0, √r), 0 = Σ λ_a p_a (λ > 0), Ω₅ = B(0, √r) ∩ ⋂ B(p_a, 1).
Near-diameter graph G_T(K): pairs at distance ≥ T. T is FIXED: T = 0.99 (margin η = 0.01 for the finite-margin bridge); T = 0.97 and
0.95 are robustness checks only (no tuning). The clustering radius δ = 1/2 is one global constant, fixed once after the two failures
of plain SEP-1 (contact distances 0.044 and 0.093); SEP-1c was then re-tested at every configuration where it merges contacts.
Route to the Lean statement (to be checked against FiniteMargin.lean): Lemma SEP for all finite admissible sets of R₅ (each containing the
five contacts) gives the uniform margin 1/100 on R₅ only; Open5Fin(3/8, η) also needs the other five-contact pieces (M1-T region, SNAP
strips, band B) with margins ≥ η, the uniform η being the minimum; the compact statement then follows by crux3's finite-margin bridge.

## Rule SEP-1c (separator = the five contacts, partitioned by proximity) — SEP-1 when the contacts are pairwise ≥ 1/2 apart
Partition the separator: the clusters are the connected components of the graph on the contacts with edges |p_i − p_j| < δ = 1/2; SEP-1c
requires every cluster to contain no pair at distance ≥ T (else it fails; true at every configuration tested); each cluster gets one
ANCHORED colour, the 5 − #clusters leftover colours are FREE. Boundary lists: every other x gets the free colours plus the anchored colours of the clusters none of
whose contacts is at distance ≥ T from x. Extend: list-colour each component of G_T(K) − {contacts} from these lists (set-dependent).
When all contact distances are ≥ 1/2, SEP-1c = SEP-1 (up to relabelling): contact p_a gets colour a and L(x) = {a : |x − p_a| < T}; plain
SEP-1 stays defined for every configuration. Equivalent forms: (i) precolouring extension of G_T(K) with the contacts
precoloured 0..4; (ii) a **contact-separating Borsuk partition**: K = K_0 ∪ … ∪ K_4, p_a ∈ K_a, no pair at distance ≥ T inside a part.
SEP-1 imposes no representation by a fan, a power diagram or a landscape with a shift (it allows any list-respecting assignment; e.g. it
colours the PowK sets, on which every power diagram of the contacts fails). By S0 the Voronoi assignment of the contacts respects the
lists of SEP-1; whenever the Voronoi colouring is proper, SEP-1 admits it.

**Lemma SEP (conjecture, the proof target):** for every admissible K whose configuration lies in the Open5 residual R₅ (low5/NOTE.md §4),
SEP-1c colours K at T = 0.99. (Numerically it held at T = 0.95 at every configuration tested; plain SEP-1 needs the contacts pairwise
≥ 1/2 apart: it failed at T = 0.95 at E6, where two contacts are 0.093 apart, and at T = 0.97 at the light crux5 configuration.)

## Admission — CERTIFIED (exact arithmetic)
sep_cert.py: for each of the 95 exact blockers a SEP-1c colouring (found by SAT) is re-checked with Fractions at T = 99/100 and T = 19/20
(contacts get their cluster colours; every other colour is free or anchored at clusters with no contact at squared distance ≥ T²; no
monochromatic pair at squared distance ≥ T²): 95/95 at both levels. petersen_cert.py: the explicit Petersen list assignment (contacts
p_a → a; z_jk → 12,13,23 ↦ 0; 02,03,04 ↦ 1; 14,34 ↦ 2; 24 ↦ 3; 01 ↦ 4) is an exact SEP-1 colouring of K_c for c = 49/80, 31/50, 5/8, 63/100
(r = 0.30013–0.31752) at both levels. So the rule passes every Petersen and KKM blocker of R086/R091/R092 — certified.

## Evidence (numerical)
| test | result |
|---|---|
| admission: 95 exact blockers (R086 low5/exact 26, PowK 12, open5 AL/EQ 21, AL-R5 9, EQ+ 24, ATLAS2 3) | SEP-1 and SEP-1c colour all at T = 0.99, 0.97, 0.95 (sep.py); SEP-1c certified at 99/100 and 19/20 (above) |
| Petersen 15-point set (low5; petersen_adm.py, c = 0.6125–0.63, r 0.3001–0.3175, T = 1, 0.99, 0.97, 0.95) | SEP-1 and SEP-1c colour all 32 cases (numerical). At r = 0.3125, T = 0.99 the float instance is the Petersen list problem on the ten non-contact points (z_jk near-diametral to p_j, p_k: list {0..4} ∖ {j,k}; edges among the z's = disjoint pairs); the assignment 12,13,23 → 0; 02,03,04 → 1; 14,34 → 2; 24 → 3; 01 → 4 solves it (combinatorially checked: labels avoid both indices, same-colour pairs intersect) — the blocker of every power diagram becomes a solvable list instance |
| value vs unrestricted colourings (sepval.py) | SEP-1 = COL on crux5_r333 0.902784, b0333_610 0.871968, ub_nr0333 0.812218, PowK/AL sets; worse only on small R092 sets (E6 0.824 vs 0.642) |
| exists-forall pool CEGAR, plain SEP-1 (sep1_cegar.py; SAT master over ALL admissible subsets of a pool, incl. points near-diametral to 2–4 contacts; pools 700–4000) | MASTER UNSAT (every admissible subset coloured) at 16 configurations at T = 0.99, 11 of 12 at T = 0.97, 8 of 9 at T = 0.95 |
| plain SEP-1 counterexamples (float pools) | crux5 configuration (weights 1/3, 1/3, 1/3, 10⁻⁶, 10⁻⁶; p3, p4 0.044 apart; r = 1/3, inside the bulk) at T = 0.97: 548 points, COL 0.7346; E6 (p1, p3 0.093 apart) at T = 0.95: 149 points, COL 0.563. Minimal cores (sepmin.py): 8 and 5 points, 2-list parity paths; exact versions up to T = 197/200 in the Barrier section |
| refinement SEP-2 (lists cut to the 2 nearest contacts: a 2-SAT rule) | FALSIFIED: pool counterexamples at E6 (r 0.37, 153 points) and the crux5 configuration (560 points), both SEP-1-colourable |
| greedy rule GN (outer points first, nearest free contact) | colours all 95 blockers at T = 0.99 but FALSIFIED by 9–11-point targeted sets at nearreg0333, E1b, drq03705 (gn_adv.py), all SEP-1-colourable |
| patch extension (patch.py: SEP-1-colour K − x, insert x; when x is blocked, recolour only N(x) (radius 1) or N(x) ∪ N(N(x)) (radius 2), all other colours frozen) | x had a free colour in 95–99.5 % of 7,700 trials; of 135 blocked insertions radius 1 repaired 125, radius 2 repaired the other 10 (E1b union set 1, b0333_610 9; radius-2 patches hold 16–37 % of the set). A single classical Kempe swap (α/β chain, anchored contacts fixed) repaired NONE of the 135: the α/β components are large and hit anchors or short lists |
| SEP-1c (δ = 1/2): admission | colours all 95 blockers at T = 0.99, 0.97, 0.95; colours both SEP-1 counterexamples |
| SEP-1c pool CEGAR (pools 1250–6000) | every admissible pool subset coloured — T = 0.95: the 10 close-contact configurations (E3–E6, AL-R5 cont_d0.020, drq_03705, front_d0.03, ATLAS2 d0.03, PowK drq03705, crux5), 8 random non-light ones (rc01, rc02, rc04–rc06, rh00, rh01, rh03), al_m2, front_d0.04, cont_d0.040, E2, fr037; T = 0.97 with 6000-point pools: E1b, nearreg0333, adv036; T = 0.93: E1b, E6, adv036, drq03705, nearreg0333. No SEP-1c counterexample found (still running: rc00, rc07, al_h1 at 0.95; 9 new random configurations at 0.97) |
Observed (numerical): two choices per point and the greedy order failed on explicit float sets; radius-1 patch repair failed in 10 of 135
blocked insertions (radius 2 repaired all 10) and single Kempe swaps repaired none; full boundary lists (SEP-1c) coloured every set tried.

## SEP-1 versus the other set-dependent families on the hardest known sets (max monochromatic distance; numerical upper bounds)
| set | COL (any colouring) | SEP-1 | FAN (rotation + apex per K) | A8 (8 aligned-relative fans, apex per K) |
|---|---|---|---|---|
| crux5_r333 (certified β₅ ≥ 0.90277) | 0.902784 | 0.902784 | 0.902784 | 0.90278 |
| b0333_610 (β₅ ≥ 0.87 DRAT) | 0.871968 | 0.871968 | 0.905093 | 0.92123 |
| ub_nr0333 | 0.812218 | 0.812218 | 0.818790 | < 0.8 floor not reached by A8 search |
SEP-1 attains the unrestricted optimum on all three; fans lose up to 3.3 % (b0333), the finite atlas A8 up to 4.9 %.

## Barrier for the singleton separator — PROVED (exact arithmetic; gadget.py, files o5/gadgets/*.json)
Minimal plain-SEP-1 failures (sepmin.py on the two float counterexamples) are 2-LIST PARITY STRUCTURES inside one type region
Ω_F = {x ∈ Ω₅ : |x − p_b| ≥ T ∀ b ∈ F}, |F| = 3, F containing the near-coincident contact pair: E6 (T 0.95): path [2]–[0,2]–[0,2]–[0,2]–[0]
(5 points); crux5 configuration (T 0.97): path [2]–six [0,2]–[2] (8 points). gadget.py rebuilds such structures by optimisation, rounds
them to rationals (denominators dividing 5·2³⁶) and checks EXACTLY; gadget_check.py re-checks every file independently (Fractions only):
contacts on the sphere, pairwise ≤ 1, exact weights λ > 0 with Σλ_a p_a = 0 and affine rank 4; gadget points strictly inside the ball
(the contact set stays the five contacts), |x − p_a|² ≤ 1, all pairs ≤ 1; exact lists L(x) = {a : |x − p_a|² < T²} and near-diametral
graph (≥ T²); exhaustive list-colouring search with p_a ↦ a — no colouring. Result: ALL 17 GADGETS CERTIFIED.
| configuration | T (exact) | certified gadgets (points incl. contacts) |
|---|---|---|
| crux5_r333 (r = 5592405/2²⁴, contacts p3, p4 0.044 apart) | 97/100, 39/40, 49/50, 197/200 | parity paths [2]–k×[0,2]–[2], k = 6, 8, 10 (13–17 points); odd near-diametral cycles of k = 5 (T 97/100), 9, 15, 21 (T 197/200) points of list {0,2} (10–26 points) |
| E6 (r ≈ 0.36999, contacts p1, p3 0.093 apart) | 19/20 | parity paths [2]–k×[0,2]–[0], k = 3, 5 (10, 12 points) |
So plain SEP-1 is false at T = 197/200 (margin 1.5 %) — proved, at the crux5 and E6 configurations. At T = 99/100 no gadget of these
families was found (optimiser: best squared-distance slack −0.0035 at crux5; −0.028 to −0.032 at E6 for T ≥ 0.96) and the pool CEGARs
found no plain SEP-1 failure: whether plain SEP-1 holds at the target T = 0.99 is open (its failure threshold at crux5 is ≥ 0.985,
proved). SEP-1c colours every certified gadget set (gadget_sep1c.py, numerical), since it merges the near-coincident pair.

## Lemmas W′, W2′ (type regions) — PROVED
Setting: |p_a|² = r, Σ λ_a p_a = 0, λ_a > 0, Σ λ_a = 1, T² > 2r (F ≠ ∅; if T² > 4r there are no far pairs at all). For F ⊆ {contacts}: Λ_F = Σ_{b∈F} λ_b, q_F = Σ_{b∈F} λ_b p_b, type region
Ω_F = {x ∈ Ω₅ : |x − p_b| ≥ T ∀ b ∈ F} (the points whose SEP-1 list is contained in the complement of F).
- W′: Ω_F ≠ ∅ ⟹ Λ_F (T² − 2r) ≤ 2√r |q_F|.
- W2′: Ω_F contains a pair at distance ≥ T ⟹ Λ_F (T² − 2r) ≤ 2√(r − T²/4) |q_F|.
Proof. For x ∈ Ω_F and b ∈ F, |x − p_b|² ≥ T² gives ⟨x, p_b⟩ ≤ (|x|² + r − T²)/2, so −|x||q_F| ≤ ⟨x, q_F⟩ ≤ Λ_F (|x|² + r − T²)/2, i.e.
Λ_F (T² − r − |x|²) ≤ 2|x||q_F|; replacing |x|² by r decreases the left side and increases the right. For W2′ average the inequalities of
x and y (the midpoint z = (x + y)/2 need not lie in Ω_F): ⟨z, p_b⟩ ≤ (σ + r − T²)/2 with σ = (|x|² + |y|²)/2 ≤ r, so Λ_F (T² − r − σ) ≤
2|z||q_F|, and |z|² = σ − |x − y|²/4 ≤ r − T²/4. ∎
Special cases: |q_F| ≤ (1 − Λ_F)√r (Σλ = 1) gives W: Ω_F ≠ ∅ ⟹ Λ_F ≤ 2r/T² (F = all contacts: S0, lists never empty; a singleton list
{a} needs λ_a ≥ 1 − 2r/T², ≥ 0.2358 in the bulk r < r_B at T = 0.99) and W2: a far pair in Ω_F ⟹ Λ_F ≤ g(r, T) = 2√(r(r − T²/4)) / (T² − 2r +
2√(r(r − T²/4))) (g = 0.41, 0.52, 0.66 at r = 0.301, 1/3, 0.3745).
Checks at T = 0.99. EXACT (wexact.py, Fractions, the 8 exact blocker configurations): at nearreg0333, fr031 and al_h7, W′ proves every
|F| = 3, 4 region empty and W2′ proves every |F| = 2 region free of far pairs — so there every SEP-1 list has ≥ 3 colours and points with
the same 3-list are pairwise non-adjacent (PROVED). Numerical (wcheck.py, multistart SLSQP, 20 configurations, 600 type regions): no
violation of W′ or W2′; at the 17 configurations without near-coincident contacts W2′ proves 186 of the 194 nonempty |F| ≥ 2 regions
free of far pairs, 6 of the other 8 contain far pairs (|F| = 2 at adv036, E1b), 2 are open (rh01, rh02). The four-contact regions are
nonempty exactly at the three configurations with a contact weight ≥ 1 − 2r/T² (crux5, drq03705, E6); the certified plain-SEP-1
failures above are at two of them (crux5, E6).

## Proof plan (what Lemma SEP needs; none of it is done)
1. Induction on |K| from the contacts: insert one point x into an SEP-1c-coloured K − x. Needed: a PATCH LEMMA — for EVERY SEP-1c colouring
   of K − x, a recolouring supported in a geometrically described patch around N(x) admits x. Data: radius 1 suffices in 125 of 135
   blocked insertions, radius 2 in all 135 (random SAT colourings, not adversarial ones); classical Kempe swaps never.
2. Geometry available: S0–S2, W′, W2′ (lists non-empty; short lists need heavy contacts; same-type points independent when W2′ holds;
   at nearreg0333, fr031, al_h7 every list has ≥ 3 colours and same-type points are independent — proved). Missing: the colouring step
   for lists of size ≥ 3 on the far graph (far pairs exist inside one-contact type regions at most configurations).
3. Alternative: a topological existence argument for contact-separating partitions (no candidate yet).

## Proved facts (five-contact geometry)
**S0 (lists never empty).** For x ∈ B(0, √r): Σ λ_a ⟨x, p_a⟩ = ⟨x, 0⟩ = 0 with λ_a > 0, so some a has ⟨x, p_a⟩ ≥ 0 and
|x − p_a|² = |x|² + r − 2⟨x, p_a⟩ ≤ 2r < 3/4: x is within 0.867 < T of some contact. In particular the nearest contact is always in the SEP-1 list L(x) (under SEP-1c a merged
cluster may forbid its anchored colour, but then free colours exist and are always allowed). ∎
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
- SEP-1c survived every admission test and every adversary run so far (numerical); it is the Open5 candidate of the separator/list route,
  and Lemma SEP (SEP-1c, T = 0.99) is the proof target. Observed: the 2-choice and greedy simplifications failed on float sets, radius-1
  patch repair failed in 10 of 135 blocked insertions and single Kempe swaps in all — a proof attempt should aim at global or radius-2
  repairs, or a topological argument.
- PROVED (exact): plain SEP-1 fails at T = 197/200 (crux5 configuration) and 19/20 (E6); no failure at T = 0.99 is known. SEP-1c
  colours every certified gadget set (numerical), so the margin claim of Lemma SEP rests on the partitioned separator.
