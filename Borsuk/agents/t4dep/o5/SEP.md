# a research track — separator + boundary-list extension (agent a research track, review review 1113 START 2; PARKED at review 1613, see first section)

Labels: **proved** (proof here; adversarial reviewer rounds 13:05–16:05, fixes applied), **proved in Lean** (lean/SepW.lean, SepBIP.lean),
**certified** (exact rational arithmetic), **numerical** (floating point; SAT is exact on the float near-diameter graphs).
Setting as low5/NOTE.md: K admissible (diam ≤ 1), five contacts p_0..p_4 on S(0, √r), 0 = Σ λ_a p_a (λ > 0), Ω₅ = B(0, √r) ∩ ⋂ B(p_a, 1).
Near-diameter graph G_T(K): pairs at distance ≥ T. T is FIXED: T = 0.99 (margin η = 0.01 for the finite-margin bridge); T = 0.97 down
to 0.88 are robustness checks only (no tuning; by monotonicity a colouring at T′ < T is one at T). The clustering radius δ = 1/2 is one global constant, fixed once after the two failures
of plain SEP-1 (contact distances 0.044 and 0.093); SEP-1c was then re-tested at every configuration where it merges contacts.
Route to the Lean statement (to be checked against FiniteMargin.lean): Lemma SEP for all finite admissible sets of R₅ (each containing the
five contacts) gives the uniform margin 1/100 on R₅ only; Open5Fin(3/8, η) also needs the other five-contact pieces (M1-T region, SNAP
strips, band B) with margins ≥ η, the uniform η being the minimum; the compact statement then follows by crux3's finite-margin bridge.

## Review 1613 — what do the five contacts buy? Lemma R and the residual test ⇒ SEP-1c PARKED
**Lemma R (what the contacts force on the residual H = G_T(K) − contacts; PROVED, vertex level; W′, W2′, S0, BIP₀ also in Lean).**
For x ∈ K let F(x) = {contacts at distance ≥ T}, L(x) = complement (SEP-1 list). (R0, S0) L(x) ≠ ∅. (R1, W′) F(x) ⊇ F forces
Λ_F (T² − 2r) ≤ 2√r |q_F|; with Σ λ_a = 1 a singleton list {a} needs λ_a ≥ 1 − 2r/T². (R2, W2′) two residual vertices with the same
far set F are non-adjacent unless Λ_F (T² − 2r) ≤ √(4r − T²) |q_F|. (R3, BIP₀) for pairwise non-acute F (|F| = 3), adjacent vertices of
Ω_F lie on opposite sides of span(p_F). What is contact-specific: R0 and the weight consequences of R1–R2 need the balance Σ λ_a p_a = 0
with λ > 0 (0 inside the contact simplex; it makes |q_F| small against Λ_F); the displayed inequalities themselves use only norm bounds
and nonnegative weights, and R3 uses the balance only for linear independence. A generic 5-point separator S ⊂ K has no balance
(0 need not lie in conv S): its lists can be empty.

**Test (residual.py, residual_summary.py; all 95 exact blockers of R086/R091/R092 + the Petersen set at c = 0.625, 0.63; T = 0.99,
0.95 and each set's tight level v + 0.003; numerical, SAT exact on the float graphs).** Control: a generic separator = 5 random
non-contact points of K (3 draws per set; lists relative to them, clustered as in SEP-1c) — it changes both the lists and the residual
vertex set, so it is a control, not an isolation of the balance. "Core" = what remains after iteratively deleting x with
deg_H(x) < |L(x)|: any obstruction lives there (S3), but a nonempty core is not itself an obstruction.
| T = 0.99 | contacts as separator | generic separators (control) |
|---|---|---|
| empty lists (sets ≤ 700 points) | 0 of 7,694 residual vertices | 13 of ≈ 23,082 vertex exposures |
| adjacent short-list (≤ 3 colours) vertices with the same list | 0 (97 sets) | 32 in 20 of 291 draws |
| nonempty core (sets / draws) | 65 of 97 (15,509 vertices, 879,006 edges) | 134 of 291 |
| core vertices with ≥ 4 colours | 67 % (low5 cores, 17–2,114 vertices); KKM/Petersen cores 6–20 vertices, mostly 3 colours | — |
| all residual components bipartite | 18 of 97 sets | 56 of 291 draws |
Per family at T = 0.99 (contacts: nonempty cores, all-bipartite residual; control draws in brackets): Petersen 2/2, 0/2 (0/6, 0/6);
PowK 8/12, 8/12 (2/36, 10/36); d5 6/21, 3/21 (0/63, 36/63); EQ/E 12/24, 4/24 (28/72, 10/72); AL-R5 9/9, 3/9 (19/27, 0/27); ATLAS2 3/3,
0/3 (9/9, 0/9); low5 25/26, 0/26 (76/78, 0/78). At T = 0.95 and the tight levels same-list short edges do occur with the contacts
(1,936 resp. 6,479), never where W2′'s inequality excludes them.
Reading: the contacts restrict single vertices (non-empty lists; same-list short vertices never adjacent at 0.99) but not the residual
COMPONENTS where an obstruction would live: at T = 0.99 every one of the 879, edges joins vertices with different lists or with
≥ 4 colours — exactly the edges Lemma R does not address; two thirds of the core vertices keep ≥ 4 colours; residual odd cycles are as
frequent as in the control; the anchoring makes cores more frequent than in the control (lists shrink). The Petersen residual is the
Petersen graph with 3-lists and degree 3 = list size; its colourability follows from the degree-choosability theorem (Erdős–Rubin–
Taylor; its only block is neither a clique nor an odd cycle) — geometry is unnecessary there.
**Conclusion: no contact-specific component restriction sufficient for extension emerged ⇒ SEP-1c PARKED (not refuted: no
counterexample on admissible sets; not worth a separate bet — the remaining problem is the list-extension problem open3b pursues).**
Reopen on a named mechanism: a lemma using Σ λ_a p_a = 0 for edges between different type regions, or a degree bound in the
≥ 4-colour cores. Kept as tools: Lemma R (proved; Lean), the certified admission (95/95 + Petersen), the certified plain-SEP-1 barrier,
the near-losslessness data (SEP-1c = COL on 29 of 30 adversarial sets).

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

**Lemma SEP (conjecture, the proof target):** for every finite admissible K (containing the five contacts) whose configuration lies in
the Open5 residual R₅ (low5/NOTE.md §4), SEP-1c colours K at T = 0.99. (Numerical status: no failure at T = 0.88–0.99 at ~50
configurations; SEP-1c = unrestricted COL on 29 of 30 adversarial dcegar sets. Plain SEP-1 is refuted — certified — up to T = 197/200
where two contacts nearly coincide.)

## Admission — CERTIFIED (exact arithmetic)
sep_cert.py: for each of the 95 exact blockers a SEP-1c colouring (found by SAT) is re-checked with Fractions at T = 99/100 and T = 19/20
(contacts get their cluster colours; every other colour is free or anchored at clusters with no contact at squared distance ≥ T²; no
monochromatic pair at squared distance ≥ T², every monochromatic pair checked exactly): 95/95 at both levels. petersen_cert.py: the explicit Petersen list assignment (contacts
p_a → a; z_jk → 12,13,23 ↦ 0; 02,03,04 ↦ 1; 14,34 ↦ 2; 24 ↦ 3; 01 ↦ 4) is an exact SEP-1 colouring of K_c for c = 49/80, 31/50, 5/8, 63/100
(r = 0.30013–0.31752) at both levels. So the rule passes every Petersen and KKM blocker of R086/R091/R092 — certified. Logs: o5/logs/sep_cert.log, petersen_cert.log, gadget_check.log, SepW_lean.log.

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
| SEP-1c pool CEGAR (pools 1250–6000) | every admissible pool subset coloured — T = 0.97: 9 new random non-light configurations (o5/rconf2; 8 done, rc03 running), the δ-test configurations with one contact pair 0.40/0.45 (merged) or 0.55 (not merged) apart (o5/pconf), E1b, nearreg0333, adv036 with 6000-point pools; T = 0.95: the 10 close-contact configurations, 9 random (rconf rc00–rc02, rc04–rc06, rh00, rh01, rh03), al_m2, front_d0.04, cont_d0.040, E2, fr037; T = 0.93: E1b, E6, adv036, drq03705, nearreg0333; T = 0.91 and 0.88: E1b, nearreg0333, adv036 (rconf2/rc03 at 0.88). T = 0.99 at 6 near-regular high-r configurations: the greedy extension colours each whole pool (uninformative). No SEP-1c counterexample found. Calibration of the adversary's power: see CALIB in STATUS |
| calibration of the adversaries (where obstructions are KNOWN: crux5 configuration floor 0.9028, b0333 floor 0.872) | pool CEGAR: found a non-5-colourable 68-point set at b0333 T = 0.83 (gap 4.8 %, 198 s), nothing in 35 min at gaps 1.2–1.4 %; low5's continuous-placement dcegar (unanchored): found at b0333 0.86, crux5 0.87 and 0.85, not at crux5 0.89; anchored version (sepdc.py): only at crux5 0.83 (STALL/MAXPTS above) — too weak to count. Heuristic reading only (not a bound): pool silence at T suggests SEP-1c's threshold ≲ T + 0.05 — configuration-dependent (at crux5 the pool missed a known obstruction even 5.8 % below) |
| values on dcegar's adversarial sets (sepval2.py; min over colourings of the max monochromatic distance) | b0333 252 points: COL = SEP-1 = SEP-1c = 0.8605; crux5 configuration, 238 / 900 / 1296 points: COL 0.8502 / 0.8531 / 0.8700, SEP-1c 0.8517 / 0.8531 / 0.8700, plain SEP-1 0.8765 / 0.9045 / 0.8934; non-5-colourable sets at T = 0.85 (LOSSLESS runs) at E1b (641 points), E6 (209), adv036 (456), nearreg0333 (141): COL = SEP-1c = 0.8501 / 0.8508 / 0.8501 / 0.8503, plain SEP-1 loses only at E6 (0.8603); all 30 dcegar sets: SEP-1c = COL on 29 (19 configurations), +0.0016 on one |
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
So plain SEP-1 is false — proved: 17 gadgets certified in total, the crux5 configuration up to T = 197/200 (margin 1.5 %), E6 at
T = 19/20. At T = 99/100 no gadget of these
families was found (optimiser: best squared-distance slack −0.0035 at crux5; −0.028 to −0.032 at E6 for T ≥ 0.96) and the pool CEGARs
found no plain SEP-1 failure: whether plain SEP-1 holds at the target T = 0.99 is open (its failure threshold at crux5 is ≥ 0.985,
proved). SEP-1c colours every certified gadget set (gadget_sep1c.py, numerical), since it merges the near-coincident pair.

## Lemmas W′, W2′ (type regions) — PROVED, also in Lean
Lean: Borsuk/agents/t4dep/lean/SepW.lean (W′, W2′, S0) and SepBIP.lean (BIP₀), `lake env lean` rc 0 in 13 s each, axioms propext,
Classical.choice, Quot.sound; stated for any real inner product space.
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
violation of W′ or W2′; at the 17 configurations without near-coincident contacts the W2′ test (float evaluation) excludes far pairs
in 186 of the 194 nonempty |F| ≥ 2 regions, 6 of the other 8 contain far pairs (|F| = 2 at adv036, E1b), 2 are open (rh01, rh02). The four-contact regions are
nonempty exactly at the three configurations with a contact weight ≥ 1 − 2r/T² (crux5, drq03705, E6); the certified plain-SEP-1
failures above are at two of them (crux5, E6).

## Configuration adversaries against SEP-1c (numerical; cfgadv.py, cfggadget.py)
- A near-diametral pair inside a 3-far type region (the precondition of a 2-list gadget) exists at configurations with all contacts
  ≥ 1/2 apart: max pair distance 1.0 (r ≈ 0.35, contacts 0.58–1.0 apart, weights ≥ 0.06) — numerical counterexample candidates to
  "TYPE3 under δ-separation".
- But full gadgets need more. Joint optimisation of configuration and gadget at T = 0.99 (contacts ≥ DMIN apart, weights ≥ 0.02,
  squared-distance slack t maximised): odd near-diametral cycles of 2-list points k = 5, 7, 9: t = −0.038; parity paths between
  singleton-list points k = 2, 4, 6: t = −0.026…−0.037 at DMIN 0.5, −0.021 at 0.4, −0.0095 at 0.3; at the crux5 configuration (pair
  0.044 apart, light weights) −0.0035 (best slacks found, not certified maxima). No 2-list parity obstruction to SEP-1 or SEP-1c was
  found at T = 0.99 at any configuration.
- Why no parity gadget appears at T = 0.99 — BIP (numerical): every near-diametral pair inside a 3-far type region Ω_F crosses the
  hyperplane span(p_F), so the near-diametral graph on Ω_F is bipartite (no odd cycle of same-list points). If same-side pairs are
  never far, points on the hyperplane are isolated in Ω_F and every edge switches strict sides; a 2-colour path between singleton-list
  points then obstructs exactly when the forced end colours agree with the ends on opposite sides, or differ with the ends on one side. bipcheck.py: at all 38 configurations tried, wherever
  Ω_F contains a far pair (cfgadv configurations, crux5, drq03705, E6, AL-R5 cont_d0.020, E4), the largest SAME-SIDE pair is 0.53–0.58
  (crux5: 0.89). Configuration adversary (cfgadv.py, CA_SAME=1): with the contacts of F ≥ 0.5 (0.3) apart the largest same-side pair over
  all bulk configurations found is 0.543 (0.561); violations were found only when two contacts of F nearly coincide (0.005, 0.019 apart)
  — the regime SEP-1c clusters. BIP stays empirical.
- BIP₀ (PROVED special case; also PROVED IN LEAN, lean/SepBIP.lean, any real inner product space, any finite F, via "pairwise
  non-acute generators have an acute polar cone": the positive part w⁺ of w = Σ c_b p_b satisfies ‖w⁺‖² = ⟨w⁺, w⟩ + ⟨w⁺, w⁻⟩ ≤ 0): if
  ⟨p_a, p_b⟩ ≤ 0 for all a ≠ b in F (|F| = 3), then two points of Ω_F on the same closed side of span(p_F) are at distance ≤ √(2r) < T. Proof: the five contacts span R⁴ (a contact 4-simplex) and Pλ = 0 with all λ_a > 0, so ker P = Rλ and no
  four contacts are linearly dependent; hence p_F is independent, its Gram matrix G is positive definite and span(p_F) is a hyperplane
  with unit normal e, oriented toward the common side. Write x = w_x + s_x e (w_x ∈ span(p_F), s_x ≥ 0), same for y. As e ⊥ p_b,
  a_x := (⟨w_x, p_b⟩)_b = (⟨x, p_b⟩)_b < 0 entrywise (W′: ⟨x, p_b⟩ ≤ (|x|² + r − T²)/2 < 0). G has non-positive off-diagonal entries, so it
  is a nonsingular M-matrix and G⁻¹ ≥ 0 entrywise; hence ⟨w_x, w_y⟩ = a_xᵀ G⁻¹ a_y ≥ 0, ⟨x, y⟩ ≥ s_x s_y ≥ 0 and
  |x − y|² ≤ |x|² + |y|² ≤ 2r < T². ∎
- 3-list analogue (cfggadget.py, CG_MODE=wheel): an odd wheel (hub + odd k-cycle) of points near-diametral to two contacts (lists within
  three colours) at T = 0.99, contacts ≥ 1/2 apart: best slack −0.10 (k = 5, 7). Positive control: found at T = 0.85 (slack +0.053),
  not at T = 0.90 (−0.027).
- Monotonicity (PROVED): for one set K, SEP-1c at threshold T′ < T implies SEP-1c at T: the clusters do not depend on T and every
  intracluster distance < T′ stays < T; lists only grow and far pairs only disappear, so the same colouring works. The robustness runs at 0.97, 0.95, 0.93 are therefore stronger tests than runs at 0.99.
- Relation to unrestricted colouring (PROVED): if the separator partition may depend on K (any partition of the contacts into clusters
  without far pairs), the rule is exactly unrestricted 5-colouring — partition the contacts by colour; colours absent from the contacts
  are the free colours, and properness allows each anchored colour where it is used; conversely every valid extension is proper. SEP-1c fixes the partition
  by proximity; Lemma SEP is therefore a strengthening of Open5Fin on R₅ with anchored colour classes.

## Proof plan (what Lemma SEP needs; none of it is done)
1. Induction on |K| from the contacts: insert one point x into an SEP-1c-coloured K − x. Needed: a PATCH LEMMA — for EVERY SEP-1c colouring
   of K − x, a recolouring supported in a geometrically described patch around N(x) admits x. Data: radius 1 suffices in 125 of 135
   blocked insertions, radius 2 in all 135 (random SAT colourings, not adversarial ones); classical Kempe swaps never.
2. Geometry available: S0–S2, W′, W2′ (lists non-empty; short lists need heavy contacts; same-type points independent when W2′ holds;
   at nearreg0333, fr031, al_h7 every list has ≥ 3 colours and same-type points are independent — proved). Missing: the colouring step
   for lists of size ≥ 3 on the far graph (far pairs exist inside one-contact type regions at most configurations).
3. Alternative: a topological existence argument. Heuristic dimension count (not a proof): a type region with |F| far contacts has
   4 − |F| long directions, so its near-diametral graph behaves like the Borsuk graph of S^(3−|F|), whose chromatic number is 5 − |F| —
   exactly the SEP-1 list size. Evidence: BIP for |F| = 3 (bipartite, 2-lists); no odd wheel for |F| = 2 at T = 0.99 (3-lists). The open
   part is the consistency ACROSS type regions (edges between regions with different lists).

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

## Experiment log (each named in STATUS before running: prediction, stop, decision; results as recorded)
- SEPDEV (13:10): distance of SEP-1 colourings from the contacts' Voronoi colouring (sepdev.py: fewest points not coloured by their
  nearest contact). Prediction: few deviators (< 10 %) near Voronoi walls. Decision: yes ⇒ "Voronoi + local wall repair" lemma; no ⇒
  drop Voronoi-based proofs. Result: mixed — large low5 sets need no deviation (Voronoi already proper at 0.99), 15-point KKM witness
  sets need 2–3 of 10 (all points of those sets sit at walls). Superseded by TYPE3/W2′.
- TYPE3 (13:20): diameters of 3-far type regions at T = 0.99, 20 configurations (typediam.py). Prediction: < T when the contacts of F
  are ≥ 1/2 apart. Decision: holds ⇒ TYPE3 becomes the proof step; fails ⇒ handle parity paths directly. Result: held 20/20 (the only
  regions with diameter ≥ T contain a contact pair 0.044, 0.093 or 0.2005 apart) ⇒ W′/W2′ proved, exact at nearreg0333, fr031, al_h7.
- GADGET99 (13:30): plain-SEP-1 parity gadgets at T = 99/100 at crux5 and E6. Prediction: realisable. Decision: certified ⇒ barrier at
  the target; not ⇒ record. Result: not found at 0.99 (slack −0.0035, −0.032); certified up to 197/200 (crux5) and 19/20 (E6).
- BREADTH97 (13:42): SEP-1c pool CEGAR at 0.97 on 9 new random configurations (rconf2), stop: counterexample or 3 h. Prediction: all
  UNSAT. Result: 8/9 UNSAT; rc03 undecided after > 2.4 h (stopped at the 3 h mark).
- HIGHR99 (14:02): 6 near-regular high-r configurations (rconf4/5) at 0.99. Result: UNSAT in round 1 (the greedy extension colours
  each whole pool) — uninformative.
- DELTA (14:10): one contact pair 0.40/0.45 (merged) or 0.55 (not merged) apart, T = 0.97 (pconf). Decision: failure above δ ⇒ δ too
  small; below ⇒ merging too aggressive. Result: no failure ⇒ δ = 1/2 kept.
- CFGADV (14:15): configuration adversary (cfgadv.py) for far pairs inside 3-far regions with contacts ≥ 1/2 apart. Prediction: < 0.99.
  Result: 1.0 ⇒ executed the gadget branch (cfggadget.py, joint configuration + gadget at T = 0.99): odd cycles k = 5, 7, 9 slack
  −0.038; parity paths k = 2, 4, 6: −0.026 … −0.037 at DMIN 0.5, −0.021 at 0.4, −0.0095 at 0.3. No SEP-1c gadget.
- BIP (14:45): same-side pairs in 3-far regions (bipcheck.py, 38 configurations; cfgadv.py CA_SAME=1). Prediction: < 0.99. Result:
  ≤ 0.53–0.58 (crux5 0.89), adversary 0.543 (contacts of F ≥ 0.5 apart) / 0.561 (≥ 0.3); violations only for near-coincident contacts.
- WHEEL (14:45): odd 3-list wheels at 0.99 (cfggadget.py CG_MODE=wheel). Prediction: not found. Result: −0.10; control at 0.85 found.
- LOWT (14:52) / LOWT2 (15:25): SEP-1c at 0.91/0.88 (13 configurations decided UNSAT; E5, bulk0333, rh02 undecided). Prediction:
  failures at 0.88. Result: none.
- CALIB (14:47) / DCEGAR (15:00): adversary power where obstructions are known (crux5 floor 0.9028, b0333 0.872). Result: pool CEGAR
  finds one at b0333 0.83 (gap 4.8 %), not at gaps 1.2–1.4 % (35 min) nor at crux5 0.85 (5.8 %, > 1 h); unanchored dcegar at b0333 0.86,
  crux5 0.87, 0.85 (not 0.89); anchored dcegar (sepdc.py) only at crux5 0.83 (STALL/MAXPTS above) — too weak to count.
- LOSSLESS (15:52) / LOSSLESS2 (16:02): unanchored dcegar at E1b, E6, adv036, nearreg0333 (T = 0.85, 0.88, 0.90) and rconf2 rc00–rc05
  (0.85), then COL vs SEP-1c values (sepval2.py). Prediction: SEP-1c − COL ≤ 0.5 %. Result: equal on all 18 sets (with the 5 earlier
  dcegar sets: 22 of 23 equal, the 23rd +0.0016 at crux5; 12 configurations). LOSSLESS3 (16:10) at E3, E4, E5, drq03705, al_h7,
  fr031, bulk0333: equal on all 7 — in total 29 of 30 sets at 19 configurations; plain SEP-1 loses 0.013–0.13 wherever two contacts
  nearly coincide (E3, E4, E5, E6, drq03705, crux5, rc01) (UNSAT sets at 0.85
  at all 10 configurations: β₅ ≥ 0.85 there, float); plain SEP-1 loses up to 0.156 at E6 and 0.004 at rc01 (contacts 0.478 apart).

## Decisions
- Review 1613 (16:36): SEP-1c PARKED — see the first section (no contact-specific restriction on residual components; not refuted).
- SEP-1c survived every admission test and every adversary run so far (numerical); it is the Open5 candidate of the separator/list route,
  and Lemma SEP (SEP-1c, T = 0.99) is the proof target. Observed: the 2-choice and greedy simplifications failed on float sets, radius-1
  patch repair failed in 10 of 135 blocked insertions and single Kempe swaps in all — a proof attempt should aim at global or radius-2
  repairs, or a topological argument.
- PROVED (exact): plain SEP-1 fails at T = 197/200 (crux5 configuration) and 19/20 (E6); no failure at T = 0.99 is known. SEP-1c
  colours every certified gadget set (numerical), so the margin claim of Lemma SEP rests on the partitioned separator.
