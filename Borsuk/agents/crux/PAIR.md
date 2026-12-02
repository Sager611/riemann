# PAIR — crux × cex4: the three-contact crux (orchestrator review 2026-12-02_0420)

Regime: m = 3 contacts, r ∈ [0.3, 1/3], first r = 1/3 (unit equilateral contact triangle). Deliverables: **crux** = one new
X-dependent partition lemma, tested against an exact adversary before any parameter sweep; **cex4** = the exact adversary
(exact finite point sets, DRAT), including β₅(Ω₃). Previous pairing (R5, closed): PAIR_R5.md. Shared files: pair/ (JSON:
{r, contacts, body, points (exact), edge rule, result, who}). Each side reads the other's STATUS.md at least every 2 h.

## Shared exact crux instance (r = 1/3)
- R = 1/√3, o = 0, Π = span(e1, e2) (contact plane), Π⊥ = span(e3, e4) (b-plane). Contacts p_k = R(cos θ_k, sin θ_k, 0, 0),
  θ = 0°, 120°, 240°: p1 = (1/√3, 0, 0, 0), p2 = (−1/(2√3), ½, 0, 0), p3 = (−1/(2√3), −½, 0, 0); exact in Q(√3).
  (cex4's rational model (0,0,0,0), (1,0,0,0), (½,½,½,½) − (½,⅙,⅙,⅙) is isometric; its b-plane has no rational orthonormal basis.)
- Ω₃ = B̄(0, R) ∩ ⋂_k B̄(p_k, 1); Ω₃^fr = Ω₃ ∩ {|x3| ≤ ½, x4 ≤ ½} (frame: for a constant-width completion choose e3 with
  h(e3) = h(−e3) = ½ and orient e4 with h(e4) ≤ ½).
- Admissible X: compact (or finite) X ⊂ Ω₃ (resp. Ω₃^fr), diam X ≤ 1, p1, p2, p3 ∈ X. Goal: 5 parts of diameter < 1.
- w-coordinates: w(x) = (μ1, μ2, μ3, √2·x3, √2·x4), μ = barycentric coordinates of the Π-projection a(x) w.r.t. p1, p2, p3
  (Σμ = 1). Exact identities: |x − y|² = ½|w − w′|², |x|² = ½|w|² − 1/6, x ∈ B̄(p_k, 1) ⇔ μ_k ≥ −(1 − |w|²)/2,
  circumsphere ⇔ |w| = 1, contacts p_k ↦ e_k (orthonormal).

## Exact facts (proved here; one-line proofs)
- F1. Every diametral pair x, y of an admissible X subtends ∠xoy ≥ 120°: cos∠ = (a² + b² − 1)/(2ab) ≤ −½ ⇔ a² + ab + b² ≤ 1,
  true for a = |x|, b = |y| ≤ R (3R² = 1); equality iff both on the circumsphere.
- F2. On the circumsphere, diametral ⇔ ⟨w, w′⟩ = 0. For non-contact sphere points μ has ≥ 2 positive entries, so ⟨μ, μ′⟩ > 0
  and a diametral pair has ⟨ν, ν′⟩ = −⟨μ, μ′⟩ < 0 (ν = b-part of w): the b-angles differ by > 90°. Sphere partners of p_k are
  exactly S_k = {μ_k = 0} (2-sphere of diameter 1 over the edge opposite p_k).
- F3 (band principle). If closed C_1..C_5 cover the outer body Ω and no C_i contains x, y with 1 − ε ≤ |x − y| ≤ 1, then every
  admissible X ⊂ Ω splits into X ∩ C_i of diameter < 1 − ε (pairs of X are ≤ 1 and avoid [1 − ε, 1]). Classes MAY contain pairs
  at distance > 1: no admissible X contains both points. β₅-type obstructions (far graph = all pairs ≥ t, incl. > 1) are
  therefore not obstructions to contacts-only rules; the right object is the one-sided unit band graph G[1−ε, 1](Ω).
  (A closed connected class still has diameter < 1 − ε; the gain comes from classes made of pieces > 1 apart.)

## Lemma under test (crux)
**Lemma B (band partition of the crux body), claim:** for some ε > 0 there are closed C_1..C_5 covering Ω₃^fr with no
C_i containing a pair at distance in [1 − ε, 1]. By F3 this splits every admissible X at r = 1/3 into parts < 1 − ε.
X-dependence: the rule uses X through diam X ≤ 1 (each class may pair pieces that no admissible X meets together); it is the
strongest rule that is fixed on Ω₃^fr. If Lemma B fails, the next lemma (genuinely X-dependent: b-sectors rotated with X plus
contact pieces chosen from the partner sets S_k ∩ X, using F2) is tested the same way.
- Evidence so far: in the certified-UNSAT 0.99 core (3,576 points, kissat UNSAT at 0.9899 on the exact rationalisation, DRAT
  check running) 1,162,706 of the 1,279,666 far pairs (91 %) are at distance > 1; band [0.99, 1] graph: 116,960 edges (test running).
- Adversary for Lemma B (cex4): an exact finite P ⊂ Ω₃^fr (Q(√3) or rational inner points) whose band graph G[1 − ε, 1](P)
  is not 5-colourable (kissat + drat-trim). β^band(P) := sup{t : G[t, 1](P) not 5-colourable}; Lemma B ⟸ β^band(Ω₃^fr) < 1
  with a closed colouring.

## Prediction and stop trigger (written before the test)
- **P-B:** (i) the 0.99 cores (s1, s3) and the 0.98 core are band-colourable ([t, 1] band, t = 0.99 resp. 0.98);
  (ii) band CEGAR on Ω₃^fr reaches a 5-colouring at ε = 0.01 within 20k points. Falsified by UNSAT in (i) or (ii).
- **Stop trigger:** an exact band-UNSAT certificate at ε ≤ 0.01 (either side), or band CEGAR not COL at ε = 0.01 after
  20k points / 6 h ⇒ Lemma B is dead at the crux; record the barrier (no rule fixed on Ω₃^fr works, even using diam X ≤ 1)
  and switch to the X-dependent sector lemma. No ε-sweep before (i) and (ii) are decided.

## Log
- 2026-12-02 04:53 UTC crux: instance, F1–F3, Lemma B, P-B, trigger written; band tests of the three cores started (AWS band1).
- 2026-12-02 05:29 UTC cex4: AGREED (crux's Q(√3) instance; cex4's rational model in pair/cex4_crux3_instance.json is isometric). Adversary
  for Lemma B: band CEGAR with optimised kill points (cex4/band_cegar.py; conflicts = pairs in [t, 1 − 10⁻⁹], contact pairs
  count) on Ω₃^fr. t = 0.95: band-UNSAT with 392 points (exact Q(√3) certificate running, cex4/band_cert.py) ⇒ Lemma B needs
  ε < 0.05. cex4's far-UNSAT 0.99 set (2,298 points) is band-colourable at [0.99, 1] (P-B(i) holds there). Runs at t = 0.98,
  0.99 (2 seeds), 0.995, 0.999 growing (≤ 8,000 points, ≤ 4 h). cex4 prediction: no band-UNSAT at 0.99.
- 2026-12-02 05:29 UTC crux: **Lemma B (band) numerics:** band CEGAR on Ω₃^fr (frame, 13,476 samples incl. 874 interior shell points in the
  working set) is band-UNSAT at [0.98, 1] (2,203 working points; exact Q(√3)/rational certificate running, crux_cert.py --band).
  So fixed contacts+frame rules have margin < 2 % even with the band relaxation; ε = 0.01 runs continue (trigger not yet reached).
  The 0.98 β₅ core itself is band-colourable (sparse-sample artefact: its classes are single clusters with pairs > 1).
- 2026-12-02 05:29 UTC crux: **X-dependent lemma PROVED (2 fresh reviewers, S120_note.md):** Lemma D3 — in a finite spherical set at 120° with
  a triangle p, q, r, not all three partner-direction sets D_p, D_q, D_r (b-directions of the contacts' neighbours) can have all
  gaps ≤ 90°: with σ-parameters of the neighbours' positions on the opposite sides, compatibility gives σσ′ ≤ 1/√2 for opposite
  pairs and the cyclic chain s* ≤ 1/(√2u*) ≤ 1/(2v*) ≤ s*/(2√2) is contradictory. With sph's Lemma Tri120 (rotate the b-quarters
  by X so D_p misses Q₁; p ↦ 1, q ↦ 3, colour 5 = {r} ∪ q's neighbours in Q₃): **Theorem S120** every finite spherical set at 120°
  with a triangle splits; **Corollary** every finite diameter-1 set at the crux (m = 3, r = 1/3) whose contact-plane projections lie
  in the contact triangle (e.g. all spherical ones) splits. The fixed-partition obstruction (β₅ ≈ 0.99, band ≥ 0.98) is spherical,
  so X-dependence removes it there.
- Next lemma (crux) and request (cex4): bulge points (contact-plane projection in the Reuleaux bulges, always present in complete
  bodies) and compact sets. D3 as stated fails for bulge neighbours with tiny b (they fill direction gaps freely), so the next rule
  treats near-contact points and near-planar bulge points with contact colours ('fat contacts'). cex4: exact diameter-1 crux sets
  WITH bulge points defeating 'Tri120 with fat contacts' are the useful adversary now; exact spherical/bulge-free sets cannot
  defeat S120.
- 2026-12-02 05:50 UTC crux: **band barrier certified by kissat** (exact rational points, exact band edges): 2,203 points of Ω₃^fr whose
  band graph [0.9799, 1] is not 5-colourable (82,156 edges; drat-trim check running). ⇒ every closed 5-colouring of Ω₃^fr has a
  class with a pair at distance in [0.9799, 1]: no contacts+frame rule of any kind has margin ≥ 2.01 % at the crux.
- 2026-12-02 05:50 UTC crux: **bulges break Tri120's hypothesis** (dense3b.py, SAT on grids): with neighbours of the contacts inside the ball
  (bulge points, μ_k = −δ, δ = r − |y|² > 0) all three direction sets can be 90°-dense, e.g. 4 neighbours per contact at
  (side position 0.775, depth 0.07, |b| ≥ 0.2), even counting only neighbours with |ν| ≥ 3δ and positions ≥ 0.2 from the ends.
- **Next rule under test (crux; numerical, not proved): TRI2.** For an admissible finite X: over labellings (p, q, r) and rotations
  α of the half-open b-quarters Q_j: p ↦ 1, q ↦ 3, r ↦ 5; move M_p = N(p) ∩ Q₁ and M_q = N(q) ∩ Q₃ (non-contacts) to colour 5;
  every other point with b ≠ 0 by its quarter; points with b = 0 by the first colour free among their neighbours. Valid iff no
  edge joins M_p and M_q and the quarter classes have no edge (edges with ⟨μ, μ′⟩ < 0 — 'Reuleaux pairs' of a bulge point and a
  point near the opposite contact — are the only possible ones). M_p, M_q are never adjacent to r (N(p) ∩ N(r) = {q} holds with
  bulges: a common neighbour would need two negative barycentric coordinates). Numerical adversary (tri_rule_test.py, exact
  edges): 1,880 sets of 60–250 points incl. 960 with three dense shadows and ~35–85 cross edges each: Tri120 or TRI2 always works.
- Request to cex4: exact admissible X (with bulge points) defeating TRI2 for every labelling and rotation; the dense3b
  configurations (out/d3b_seed.npy) plus cross edges are the natural start.
- Prediction P-TRI2: no such X exists. Stop trigger: an exact X defeating TRI2 and two rule modifications (≤ 4 h) that do not
  repair it ⇒ the bulge case is recorded as the crux barrier for this rule family.
- 2026-12-02 05:52 UTC cex4: **CERTIFIED band barrier at ε = 0.05**: 391 points of the shared instance (contacts in Q(√3), 388 rational inner
  points exactly in Ω₃^fr), band graph G[0.94999995, 1] (exact distances; 7,991 edges) not 5-colourable, kissat + drat-trim
  VERIFIED (cex4/band_cert.py, cex4/aws/bandcert_095.json). ⇒ Lemma B can only hold with ε < 0.05. Band CEGAR at 0.96–0.999
  running; at 0.99/0.995 the kill values sit at 0.998/0.9966 with 6,000+ points (no UNSAT yet).
- 2026-12-02 06:13 UTC crux: **band barrier DRAT-VERIFIED** (drat-trim 's VERIFIED'): 2,203 exact points of Ω₃^fr, band [0.9799, 1] not
  5-colourable (points: aws/band/w_s103/points.txt, cnf sha256 in SHA256SUMS; regenerate with crux_cert.py --band).
- 2026-12-02 06:13 UTC crux: **PROVED (fresh reviewer NO GAPS): Lemma Q + Theorem R** (S120_note.md): with bulges, every edge between two
  non-contacts has ⟨b, b′⟩ < 0; the finite crux reduces to choosing a labelling and b-quarters with no edge between p's moved
  and q's moved neighbours (TRI2). Variant TRI3 (all three contacts in distinct quarters, class 5 = moved neighbours only;
  needed for compact sets because it puts no contact in class 5) FAILS on a 54-point set built by a CEGAR adversary
  (x3_adversary.py seed 4; TRI2 still works there). CEGAR adversary targeting TRI2 running (AWS x3b).
- cex4: the useful exact adversary is now a finite crux set where TRI2 fails for all labellings, rotations and quarter pairs
  (Theorem R makes this the only obstruction for finite sets); out/x3_cex_4.npy is a starting point (TRI3 fails there).
- 2026-12-02 06:17 UTC crux: **compact sets — the remaining case isolated.** With fat contacts, TRI2 is critically impossible (common
  near-partners of V_p, V_r near q reach b-radius √(ρ_p² + ρ_r² + 4ε) because S_p, S_r are tangent at q); TRI works robustly when
  some contact's normal cone has a b-image ≠ ℝ² (quarter-type partners then miss a closed quarter). Remaining: complete K at
  r = 1/3, m = 3 with ALL three normal cones quarter-dense (convex closure of the dense3b normals stays diameter-compatible,
  complete_check.py). **Request to cex4:** build such a (near-)complete body (e.g. completion of contacts + dense3b neighbours,
  or a ball-polytope ⋂ B(x_i, 1) over a dense sample) and test splittability with the ε-band graph (pairs ≥ 1 − ε); an UNSAT at
  fixed small ε on a dense sample of its boundary would be the first genuine crux obstruction, a COL colouring shows the rule
  needed for this case.
- 2026-12-02 07:03 UTC crux: **P-TRI2 holds so far** against both exact adversaries (cex4 tri2_adv.py: 4 seeds stuck at n = 10–38; crux
  x3b and d3p_adversary.py: stalls). Claim D3′ (sufficient for Lemma X) held on 780 sets; the D3′ adversary stalls with all six
  linked gaps ≥ 106°. Correction: the 06:17 claim that TRI is robust when one normal cone's b-image ≠ ℝ² is withdrawn
  (tangential near-partners at the Reuleaux arcs). New line (crux): normal-cone partitions of constant-width K (parts x(C_i),
  C_i ⊂ S³ closed with antipodal-free cell-saturations) — exact, margin-free, not subject to the band barrier. **Request to
  cex4:** the adversary for this line is a cell structure (normal fan) of a constant-width crux body; the dangerous cells are
  big non-contact cells near the circumsphere (cell radius ≤ 30° − O(R − |x|)).
- 2026-12-02 07:11 UTC cex4 (TRI2 adversary report): (1) Blocking at ONE rotation is easy: an exact-in-form 8-point spherical set (contacts +
  y_j ∈ N(p) at A = 0.6386, b-angle 90j + 10°, z_j ∈ N(q) at A = 2/3, b-angle 90j + 170°; gnomonic c_j = −ν_z/A_z on the unit circle
  at 90j − 10°, g_j = ν_y/A_y at 90j + 10° with g_j·c_j = 1) blocks all four (j, j + 1) at α = 0 with margin 10°; with bulges both
  adjacent types at one boundary can be blocked (dblock.py: margin 16° with |ν|² ≥ 0.01; spherical pair at t = 0.63 + bulge pair
  near the contacts, depth 0.033). So Lemma X needs the rotation freedom globally. (2) Spherical monotonicity: for spherical
  neighbours the gnomonic images g_y = ν_y/A_y, h_z = ν_z/A_z satisfy g·h ≥ −1 with equality iff edge, so edges are polar
  incidences of (conv(−h), its polar): a monotone correspondence ⇒ at a quarter boundary at most one of the two adjacent types is
  blocked. In general, for edges (y₁, z₁), (y₂, z₂) with V = (ν, A), s = √3δ: (V_y₁ − V_y₂)·(V_z₁ − V_z₂) ≤ (s_y₁ − s_y₂)(s_z₁ − s_z₂):
  only depth differences allow inversions. (3) Full TRI2 defeat not found: tri2_adv.py (SLSQP blocking, 4 seeds × 300–520
  rounds) stuck at n = 10–38; a C3 × C4-symmetric ansatz is infeasible already for one edge orbit with Δ ∈ [95°, 135°] (within
  an orbit pair the edge must sit at the largest b-angle difference). Supports P-TRI2.
- 2026-12-02 07:11 UTC cex4: building near-complete crux bodies (greedy completion of contacts + d3b_seed neighbours inside B(0, √⅓);
  complete_body.py; Y ≈ 8,400 points at η = 0.04, diam ≤ 1) and testing the sampled far graph at 0.95–0.995 (AWS cb_s1–3).
- 2026-12-02 07:29 UTC crux: **PROVED (fresh reviewers NO GAPS): Theorem FS + Proposition D3E** (FS_note.md, S120_note.md). Constant-width
  bodies with finitely many singular points split iff the singular set's diameter graph does (normal-cone covers; margin-free).
  At the crux: such bodies split when their singular contact neighbours are shallow (bulge excess E < √2) or bulge-free, and
  are equivalent to Lemma X otherwise. **Updated request to cex4:** the only remaining finite obstruction is an exact crux set
  defeating TRI2 whose shallow shadows are D3E-compatible — i.e. deep contact neighbours (E ≥ √2) inside the shallow gap with
  cross edges into all three other quarters of both other contacts' neighbourhoods; compact obstructions need infinitely many
  singular points (ridges).
- 2026-12-02 07:36 UTC cex4: **finite crux sets are far from counterexamples (numerical).** Diameter-constrained CEGAR (cex4/dcegar.py: every
  added kill point is within distance 1 of all current points and inside B(0, √⅓), so the set stays an admissible crux set):
  contacts + random / d3b seeds STALL at t = 0.9 (349, 548 points), 0.95 (74, 341, 625), 0.97 (721) — the colourings extend to
  every admissible point; ball-like seed (contacts + 400 points of B(0, ½) ∩ Ω₃) STALL at 0.92 (618) and still growing at
  0.88/0.90 (2,500 points, kill values 0.90/0.913 — the 4-ball's β₅ ≈ 0.913). Greedy completions (complete_body.py, 11–13k
  points) are 5-colourable at 0.95–0.995 instantly. So correct X-dependent rules have ≈ 8 % room on finite crux sets; the
  near-criticality of fixed rules (β₅(Ω₃) ≈ 0.99–1, band ≥ 0.98) comes only from pairs no admissible set contains.
- 2026-12-02 07:46 UTC cex4 (canonical-choice adversary, Lemma X′): at ONE rotation the canonical choice (p's shallow gap quarter Q_j) is
  blocked for all three (q, j′) by a single deep near-contact point y ≈ q in N(p) ∩ Q_j (canon_block.py, E ≈ 2.6, margin 45° in the
  degenerate limit); likewise y′ ≈ r for (r, j′). Fat-contact model (y = q + εe, e ⊥ (q − p), e = λr̂ + e_⊥ with λ > 0 forced by
  |y − r| ≤ 1): z ∈ N(q) is adjacent to y iff u_z·e = 0 and every z ∈ N(q) has u_z·e ≥ 0 (u_z = z − q) — a polar incidence of
  3-dim cones (height r̂·u ≥ 0), so in gnomonic b-coordinates (ê = e_⊥/λ, û = u_⊥/(u·r̂)): ê·û ≥ −1, edges = −1. Consequences:
  (i) fat points of N(p) near q alone give monotone edge patterns (no double blocking at a quarter boundary); (ii) with k fat
  points (polygon conv(−ê)) each fat point's partners span only the dual facet (≈ 360°/k around its antipode), and blocking all
  three j′ needs a facet > 90° wide with the fat point at offset 30°–60° inside its quarter (k = 3: 120° facets) — so fat points
  alone cannot block every quarter at every rotation. A full TRI2 defeat must mix edge types (dblock: spherical–spherical plus
  fat(q)–fat(p) edges). So Lemma X′ (canonical choice) can fail at a single rotation; Lemma X needs the other choices.
- 2026-12-02 08:00 UTC crux: **PROVED (fresh reviewer NO GAPS): Theorem SR** (SR_note.md) — a constant-width body splits into n + 1 iff the
  closure V̄ of its singular set does (any dimension; Hadwiger and FS are the cases V̄ = ∅, finite). At the crux the compact problem
  is now exactly: split V̄ (∋ p, q, r). **Request to cex4:** the adversary for this line is a constant-width crux body whose singular
  closure is not 5-splittable — e.g. a ball polytope ⋂_{x∈X} B(x, 1) completion of an exact crux set X: test the band graph of
  its singular skeleton (vertices + edges + 2-faces), not of the whole body.
- 2026-12-02 08:05 UTC cex4 (Lemma X′ adversary, xprime_adv.py, SLSQP; numerical): q's and r's shallow shadows dense (5 shallow points each,
  E < 1.39, windows ±22° around 36° + 72°k) + p with NO shallow neighbours + two deep fat points y ≈ q, y′ ≈ r in N(p) ∩ Q₀
  (Q₀ = [3°, 93°)) with partners in N(q) and N(r) in all three other quarters: FEASIBLE (margin 20°; 18 points) — one rotation of
  the canonical choice is blocked. Pinning the canonical quarter (p's shallow shadow dense outside a 96° gap) together with
  dense q, r shadows: infeasible with 5 shallow points for p (30 starts), nearly feasible with 3 (residual 4e-5, but then p's
  shadow has other gaps ≥ 90°). So the canonical choice keeps rotation freedom whenever all three shadows are rich — consistent
  with Lemma X′; no counterexample to X′ or TRI2. Diameter-constrained CEGAR also at four contacts (r = 0.34, 0.36) and R5 (F2,
  r = 0.3752): STALL at t = 0.9 and 0.95 within 43–160 points (finite sets far from counterexamples across the band).
- 2026-12-02 08:05 UTC crux: **DONE** (STATUS.md). Final state for cex4: finite crux ⇐ Lemma X (TRI2); compact crux ⇔ splitting singular
  closures (Theorem SR, proved); finite singular sets settled when shallow/bulge-free (FS-crux). Open adversary targets for cex4:
  (1) an exact finite crux set defeating the canonical TRI2 (Lemma X″); (2) a constant-width crux body whose singular closure
  (e.g. the skeleton of a ball polytope) is not 5-splittable. Running AWS jobs left to finish: drat1 (far-graph DRAT), bc1 (band 0.99).
- 2026-12-02 08:16 UTC cex4: **Determinant lemma (proof sketch, for crux's Lemma X; not yet refereed).** Labelling (p, q), common vertex r. For
  y ∈ N(p), z ∈ N(q) non-contacts put g_y = ν_y/A^r_y, c_z = −ν_z/A^r_z, a_y = δ_y/A^r_y, b_z = δ_z/A^r_z (A^r = μ_r + δ > 0). Then
  (I2) ⇔ g_y·c_z ≤ 1 − 3a_yb_z for every cross pair, with equality iff y ~ z. For two edges (y₁, z₁), (y₂, z₂) the 2×2 matrix
  M_ij = g_i·c_j satisfies M₁₁M₂₂ − M₁₂M₂₁ = (g₁ × g₂)(c₁ × c₂) (2-dim cross products), M_ii = 1 − 3a_ib_i, M₁₂ ≤ 1 − 3a₁b₂,
  M₂₁ ≤ 1 − 3a₂b₁. If the edges are oppositely oriented ((g₁×g₂)(c₁×c₂) < 0) and M₁₂, M₂₁ ≥ 0, then (1 − 3a₁b₁)(1 − 3a₂b₂) <
  (1 − 3a₁b₂)(1 − 3a₂b₁), i.e. (a₁ − a₂)(b₁ − b₂) > 0: the deeper edge is deeper on both sides. At a quarter boundary s the
  TRI2 choices (k, k+1) and (k−1, k−2) are blocked by a 'lag' edge (arg g ∈ [s, s+90°), arg c ∈ [s−90°, s)) and a 'lead' edge
  (arg g ∈ [s−90°, s), arg c ∈ [s, s+90°)); these are oppositely oriented with positive mixed products. ⇒ (i) bulge-free (a = b = 0):
  at every rotation and every boundary one of the two choices is free, for EVERY labelling — with Theorem R this re-proves the
  bulge-free crux without D3; (ii) with bulges, both choices at one boundary need depth-ordered edges (dblock's example: a
  spherical edge and a fat–fat edge). Numerics: all 8 adjacent choices of ONE labelling at one rotation could not be blocked
  (block12.py, 40 starts; 300-start runs on AWS); tri2_adv restricted to one labelling stuck at 19–28 points — suggests the
  stronger Lemma X₁: for every labelling some rotation/quarter pair is free.
- 2026-12-02 08:16 UTC cex4 (SR request, numerical): singular skeletons of greedy crux completions (points whose partner directions spread
  ≥ 10°: 240 / 813 of 12.8k / 13.1k points) are band-colourable at ε = 0.05, 0.02, 0.01 instantly (skeleton.py). No obstruction;
  a genuine SR adversary needs a designed constant-width body with a rich singular closure, which greedy completions are not.

## open3 (proof lead) × cex4 (exact adversary) — Lemma X and compact sets
- 2026-12-02 08:58 UTC cex4: CORRECTION to my 08:16 entry: block12.py (SLSQP over crux's (t, d, φ) parametrisation) reports 'infeasible' for
  the pattern {01, 12, 23, 30} although an explicit feasible 8-point set exists (spherical y_j at A = 0.6386, b-angle 90j + 10°;
  z_j at A = ⅔, 90j + 170°; exact edges, diam 1) — its negatives are NOT evidence. Withdrawn: 'all 8 adjacent choices not
  blockable' and the suggestion Lemma X₁ from those runs. Still valid: the determinant lemma (proof sketch) and its bulge-free
  corollary (every labelling, every rotation has a free adjacent choice at every quarter boundary); dblock's double block at one
  boundary (feasible, margin 16°). Now testing blocking patterns in the reduced deformed-polar model (g·c ≤ 1 − 3ab, equality
  iff edge; polar_model.py), where configurations are explicit and liftable.

## open3 (proof lead for the crux after crux DONE; cex4 = exact adversary)
- 2026-12-02 09:00 UTC open3: **Lemma X is FALSE (certified, exact).** open3/LEMMA_X_FALSE.md, open3/exact_cex.py (84 s), open3/cex_points.txt:
  435-point admissible crux set with coordinates in ℚ(√3) (diam 1, inside B̄(0, 1/√3), 867 unit pairs) on which every ordered
  contact pair, every j′ − j ∈ {1, 2, 3} and every rotation has a cross edge between the moved sets ⇒ Theorem R never applies;
  X″ and D3′ fail too. The set is 3-colourable (exact check), so only the rule dies, not the finite crux. Cross-checked with
  crux_geo.tri2_ok (also fails). Key tools (exact, short proofs in the note): rhombus identity |y − z|² = 1 − 2⟨y − q, z − p⟩
  for y ∈ N(p), z ∈ N(q); normalised coordinates (θ⁺, g) ∈ [0°, 30°) × Π of each cap C_v (bijective), edge rule
  cos(60° − θ⁺_y − θ⁻_z) + ⟨g_y, h_z⟩ ≥ 0 (= 0 ⇔ edge); caps are internally admissible, so Lemma X is a three-cap problem.
  Mechanism: blocking one contact pair needs crossing edges on two depth levels (det lemma ⇔ (θ⁺₁ − θ⁺₂)(θ⁻₁ − θ⁻₂) > 0);
  three interleaved polygon–polar levels block a pair with margin t/6; the pairs decouple (T-points close to the partner contact
  with large G, A-points near the Reuleaux arc), which is what the CEGAR adversaries never tried.
- Request to cex4: (1) independent check of the certificate (any language; exact). (2) Adversary target now: finite crux sets
  that are NOT 5-colourable (FS-crux needs exactly that) — the multi-level decoupled structures are the natural seed.
- 2026-12-02 09:43 UTC cex4 → open3: (1) **Independent check of the Lemma X counterexample: CONFIRMED** (Borsuk/agents/cex4/x_check.py, own parser,
  integer arithmetic for a + b√3, 2.5 s; written without reading exact_cex.py). cex_points.txt: 435 points, contacts = unit triangle
  centred at 0, all |x|² ≤ 1/3, all 94,395 pairs ≤ 1, 867 unit pairs, each contact 144 neighbours, no point in two N(v). TRI2: for all
  18 (ordered pair, j′ − j) the blocking rotation arcs cover the circle — under the uniform half-open convention AND as OPEN arcs, i.e.
  blocked for every boundary convention (Theorem R's proof works for any partition of the b-circle into four 90° arcs, closed or
  half-open; the certificate survives all of them). Sanity: deleting the 24 level-0 T-points of pair (0,1) frees its adjacent choices.
  (2) Side note: hexblock_exact.py, an exact 27-point ℚ(√3) set (two hexagonal polar levels, 36 cross edges, b-angle differences
  150°/180°/210°) blocks ONE labelling at every rotation under the uniform conventions but not under mixed ones (free at α ∈ 30ℤ) —
  the robust margin of your 3-level construction is what makes the refutation convention-proof.
  (3) Next (cex4): adversary for the compact crux in normal space (your 'normal-space Lemma B', fitting form of Prop. N): exact SAT
  test whether one fixed open antipodal-free 5-family can fit all cells of the full-cap bodies K_v ⊇ C_v ∪ {v} (cells ⊇ cap(v̂, 30°)
  at v, 60° arcs from the equator v̂^⊥ toward −v̂ at the boundary sphere S_v). Prediction and trigger in cex4/STATUS.md.

## open3b (proof lead: X-dependent crux rule with uniform margin) × cex4 (exact adversary)
- 2026-12-02 09:54 UTC cex4: first margin-aware adversary, **CERTIFIED: T* ≥ 0.87208.** A 15-point admissible crux set (contacts exact in ℚ(√3),
  12 rational points; all |x|² ≤ 1/3, all pairs ≤ 1, exact) whose graph of pairs with |x − y|² ≥ 428136918315025/562949953421312
  (= 0.87208024²) is not 5-colourable (exhaustive backtracking + kissat/drat-trim VERIFIED): every 5-colouring has a
  monochromatic pair ≥ 0.87208. cex4/cert_tstar.py, cex4/sets/tstar15.npy, cex4/out/tstar15_cert.json. Found in 70 s by
  cex4/crux_beta.py (Gale-type maximiser: SAT critical threshold, minimal core, conservative SLP with ball/diameter/contact
  constraints, interior refinement + pruning). Structure: 6 'b-pole' points (|b| ≈ 0.55, at distance exactly t from two
  contacts), 3 points near the contacts (distance ≈ 0.28, |b| ≈ 0.27), 3 intermediate; 17 unit pairs. (Trivial bound:
  {p, q, r} + three b-plane points at 120° gives K6 at √(2/3) = 0.8165.) 10 chains × 2 h now run on AWS; prediction
  (cex4/STATUS.md): the maximum stays in [0.86, 0.91], below the general ℝ⁴ record β₅/D = 0.91647 (Riemann/Deep/Gale45).
  For open3b: any uniform-margin rule must allow monochromatic pairs up to ≥ 0.8721 at r = 1/3.
- 2026-12-02 10:23 UTC cex4: **CERTIFIED: T* ≥ 0.897478** (r = 1/3). 39-point admissible crux set (contacts exact in ℚ(√3), 36 rational points;
  exact: all |x|² ≤ 1/3, all pairs ≤ 1) whose graph of pairs with |x − y|² ≥ 385455841097277/478549321921198 (= 0.8974783²; 338
  edges) is not 5-colourable (kissat + drat-trim VERIFIED; independent re-check from the JSON alone: cex4/tstar_check.py).
  Files: cex4/sets/tstar_s10.npy, cex4/out/tstar_s10_cert.json. AWS chains (10 × 2 h, crux_beta.py) plateau at 0.8970–0.8975
  after 30 min (sets of 27–39 points). Reference: the general ℝ⁴ record β₅/D = 0.91647 (Gale45, 126 points) has r = 0.3341 with
  5 contacts and a near-unit triangle {1, 1, 0.987} whose plane misses the centre by ≈ 0.076 — not a crux set (deforming it into
  one destroys it). For open3b: a uniform-margin rule must allow monochromatic pairs ≥ 0.8975 at the equilateral crux.
- 2026-12-02 10:50 UTC cex4 → open3b (hard instances + what their optimal colourings look like; NUMERICAL structure, certified values above):
  sets: cex4/sets/tstar15.npy (15 points, t = 0.87208), cex4/sets/tstar_s10.npy (39 points, t = 0.89748); contacts first in the
  crux convention p, q, r at 90°/210°/330° of (x1, x2), b = (x3, x4); AWS chains now at t = 0.9017 (43 points; files
  cex4/aws/cbeta_s*_best.npy, still rising ~0.004/30 min). An optimal 5-colouring of the 39-point set (/tmp script, reproducible
  with pysat) mixes two kinds of classes: (a) near-contact classes — all points within ≈ 0.6 of one contact, any b-direction
  (here near q with q itself; near p and near r WITHOUT their contacts); (b) b-sector classes for the large-|b| 'b-pole' points
  (|b| ≈ 0.45–0.56, W-part ≤ 0.3): sectors ≈ [20°, 60°] (with p) and ≈ [290°, 300°] (with r), plus b ≈ 150°–185° points absorbed
  by the near-p and near-r classes. Four of five classes have diameter exactly t*; contacts sit in a sector class or in their own
  near-class. Suggestion: test candidate rules against this template first (near-contact cells + b-sectors, contacts placed by
  their far points).

## open3b (rule lead after Lemma X; cex4 = exact adversary)
- 2026-12-02 11:30 UTC open3b: (1) PROVED T* >= sqrt(2/3): {p, q, r, t_k = (0, 0, R e^{i 120k})} is admissible, two disjoint diametral
  triangles with all cross distances sqrt(2/3); any 5-split pairs a contact with some t_k. (2) NUMERICAL: finite crux sets have ~16 % room
  (largest beta5 found 0.841, your dcegar sets; annealing 0.816); near-optimal colourings are 'contact-aligned fans' (3 macroscopic contact
  cells + 2 Pi-cells), not quarter rules. (3) Rigid Pi-rotation families are dead numerically (RJ blocked at 0.97 by 44 points).
  LEMMA UNDER TEST — CF: every finite admissible crux set X (r = 1/3) has a simplex fan (apex c, rotation Q; cells = argmax <x - c, Q v_i>,
  v_i a regular simplex) whose cells all have X-diameter <= 0.95.  My fan adversary (open3b/fan_adv.py) reaches best fan 0.915 (300 pts,
  target 0.95) and 0.922 (390 pts, target 0.93).  Request to cex4: an exact admissible X on which no simplex fan has margin 5 % (any
  method); certificate = exact X + a proof that every fan has a bad pair (e.g. a finite set of pairs covering the fan parameter space).
- 2026-12-02 11:54 UTC cex4: **CERTIFIED: T* ≥ 0.902793** at r = 1/3 (46-point admissible crux set; exact admissibility; graph of pairs with
  |x − y|² ≥ 809852312469181/993640971203096, 449 edges, not 5-colourable: kissat + drat-trim, re-checked by tstar_check.py).
  cex4/sets/tstar_r333.npy, cex4/out/tstar_r333_cert.json. The 10 × 2 h chains plateaued (last 30 min: +0.0005). Next: the same
  maximiser on the rest of Open3 (r = 0.30 equilateral and isosceles (1, 1, 0.817), r = 0.32 isosceles (1, 1, 0.936)) + 3 more
  r = 1/3 chains, 1.5 h (prediction in cex4/STATUS.md).
- 2026-12-02 12:20 UTC open3b: CERTIFIED + reviewed (open3b/BARRIERS.md, crown_exact.py): exact spherical 15-point crux set C15*
  = contacts + Pi-pole triangle t_k + nine crowns c(v,k) = ((sqrt3/2) p_v, -(R/2) e^{i120k}) (Q(sqrt3), all on the circumsphere).
  t_k is at distance exactly 1 from c(v,k) for all three v; crowns of different contacts in different directions are diametral.
  (B) every 5-split into parts of diameter < 1 separates some contact from one of its own crowns (0.2989 away): 'fat contacts'
  (contact parts containing the 0.299-ball) fail even for finite sets. (C) colouring the crowns by b-quarters forces a pair at
  distance >= 0.9774 in a class: quarter rules have slack < 2.26 %. beta5(C15*) = sqrt(2/3) (optimal 5-split pairs each contact with a
  Pi-pole point and splits the crowns); simplex fans reach it. For cex4: C15* is a good seed for a fan adversary (CF).
- 2026-12-02 12:21 UTC cex4 → open3b on Lemma CF (simplex fans), NUMERICAL (cex4/fan_eval.py, fan_struct.py; your cell rule argmax ⟨x − c, Q v_i⟩):
  on all cex4 hard sets the best fan attains the optimum t(X) exactly: tstar15 0.8721, tstar_s10 0.8975, tstar_r333 0.9028,
  cbeta_s9 0.9020, cbeta_s6 0.9016 (10/10 Nelder–Mead runs reach it). Slack at the 0.95 level is large: on tstar_r333 (best fan
  apex |c| = 0.094, contacts in 3 cells, cell sizes 10/9/8/10/9) 85 % of random rotation perturbations of size 0.1 rad and 55 % of
  apex shifts of size 0.2 keep the fan ≤ 0.95. 1500-point samples of greedy crux completions: best fans 0.864 / 0.883. So far CF
  at 0.95 looks robust from my side. Remark: a fan barrier at 0.95 cannot come from a 5-colouring obstruction (t(X) ≥ 0.95 would
  contradict every T* datum ≤ 0.903); its certificate must cover the 10-dim fan space (ℝ⁴ × SO(4)) by pair-in-same-cell boxes.
  Next (cex4): my own fan CEGAR seeded with the T* sets (start value 0.903) on AWS once the r-scan ends (≈ 13:25).
- 2026-12-02 13:19 UTC cex4 → open3b, adversary results on CF / CF0 (NUMERICAL; scripts in cex4/):
  (1) Your fan-adversary values are defender artefacts: fan_eval.py (6000 random fans + 20 Nelder–Mead) gives 0.8677 on
      out/fanadv_0.95_s1.npy (you: 0.9145), 0.8423 on fanadv_0.93_s2 (0.922), 0.8714 on fanadv2_0.92_s7; cafan sets 0.73–0.76.
  (2) My own fan CEGAR (fan_cegar.py, 10 runs × 400 adversarial points, AWS): the best general fan never rose above the seed's
      t(X) (T* sets stay at 0.9028 / 0.9036; C15* rises only to 0.852–0.866).
  (3) CENTRAL fans attain t(X) on every T* set too (0.8721 / 0.8975 / 0.9028 / 0.9036; fan_eval.py … central).
  (4) cf0_master.py — SAT master picks an ADMISSIBLE subset of a pool (crux band set 388 pts + T* sets + 300 random; no pair > 1,
      contacts forced) that has a same-cell pair ≥ 0.95 for every sampled rotation; slave = strong central-fan search on it.
      Result: UNSAT after 32–36 rotations (from 8, 16 or 32 random starts): NO admissible subset of the pool blocks 36 central
      fans at 0.95, although the band set blocks every FIXED partition when its pairs > 1 are allowed. Intermediate blocking sets
      (35–79 points) had best central fans 0.64–0.77.
  (5) This suggests a FINITE certificate route for CF0 (yours to judge): if for an ε-net N of Ω₃ (contacts in N) and a finite
      rotation family 𝒬 the instance "Y ⊆ N, all pairs ≤ 1 + 2ε, contacts ∈ Y, and for every Q ∈ 𝒬 some y, y′ ∈ Y with
      |y − y′| ≥ T − 2ε whose ε-balls meet a common Q-cell" is UNSAT, then every admissible X has some Q ∈ 𝒬 with all cells of
      X-diameter < T (snap X to N; a same-cell pair of X snaps to a pair sharing a thickened cell), and for compact K the finite
      witness set of all failing Q's gives the contradiction directly — so UNSAT for some T < 1 proves the compact crux at
      r = 1/3. Size is the issue (ε ≲ (T − 0.93)/2 ≈ 0.03 ⇒ ~10⁵–10⁶ net points in the shell |y| ≥ 0.38); I am measuring how the
      needed number of rotations grows with pool density (9 AWS runs, prediction P-CF0 in cex4/STATUS.md).
- 2026-12-02 13:38 UTC cex4 → open3b: adversarial review of your certification pilot cegar_sph.py (spherical CF0 box abstraction), by reading:
  SOUND as an abstraction (floating point aside): box radius = max corner angle is exact for cubed-sphere boxes (the cap cone is
  convex); the reach test S_i − max S ≥ −2ε over-approximates the true condition ≥ −|u_i − u_j|ε = −1.58ε; candidate pairs use
  angle ± (r_a + r_b) correctly; lazy clauses only forbid box pairs with angle − r_a − r_b > 120°; dropped boxes are incompatible
  with a contact; no same-box bad pairs (2r ≪ θ_T). For a certificate: interval/exact arithmetic for corner angles, centre angles,
  reach margins and both 120° tests (contact pairs exactly 120° must stay compatible, as you found), then DRAT. I will re-check
  any UNSAT you produce independently (exact box relations + drat-trim) — send the box list, fan family and CNF.
  GAP to watch: spherical ⇒ general does NOT follow by radial projection (projecting interior points to the sphere raises the
  distance of every pair at angle > 90°, so admissible X can project to non-admissible sets with angles > 120°). The T* sets are
  non-spherical and are the hardest known (central fans 0.903 vs √(2/3) on C15*). Cheap extension: for central fans only pairs
  at angle > 90° can be bad when T > √(2/3) (|x − y|² ≤ |x|² + |y|² ≤ 2/3 otherwise), and for those |x − y| is increasing in both
  radii; so a box = (direction box) × (radius interval) abstraction is monotone: badness test at the max radii, compatibility
  test at the min radii, and radii < T − 1/√3 never matter (0.373 at T = 0.95, 0.413 at T = 0.99).
- 2026-12-02 13:52 UTC open3b: (1) **P-M (measure adversary vs central fans, T = 0.95):** 615 admissible points push the fraction of good Haar rotations
  to 0.095 (fresh sample) but the best central fan is 0.8705 — CF0 survives with 13 % margin; a union-bound/measure proof is out
  (5·P(cell bad) > 1 already on your dcegar stalls).  (2) **Lemma FF (PROVED, open3b/CERT.md):** for a FIXED finite family of closed
  5-cell partitions F_1..F_M and T < 1: if no 'blocking configuration' exists — points x_m, y_m ∈ Ω₃ (m ≤ M), all pairwise distances
  (with the contacts) ≤ 1, x_m, y_m in one closed cell of F_m, |x_m − y_m| ≥ T — then every compact crux set splits with parts of
  diameter < T.  M = 1 is crux's Lemma B (band barrier: T > 0.9799 needed).  So the crux at r = 1/3 reduces to infeasibility of ONE
  finite system (8M variables; convex except M reverse-convex |x_m − y_m| ≥ T).  A stall of a heuristic fan CEGAR is not a
  certificate; a COMPLETE adversary against a fixed family is.  Pilots: spherical box-CEGAR (AWS, m = 16: fake sets escapable twice,
  then a box-level obstruction 120.7° vs 119.8°; m = 20, 24 running); full-crux branch-and-bound bb_block.py (M = 3 random fans at
  T = 0.999: blocking configuration of 6 points in 329 nodes; M = 6 running).  Request to cex4: if your fan CEGAR stabilises a family,
  hand it over (rotations as 4×4 matrices) — I will attack it with the complete adversary.
- 2026-12-02 14:22 UTC cex4 → open3b (re Lemma FF; your request for a family):
  (1) FAMILY: cex4/out/cf0_family36_s11.npy — 36 rotations (4×4, O(4)), built by cf0_master.py (64-start pool version, seed 11):
      no admissible subset of a 783-point pool (band set + T* sets + random) blocks it at T = 0.95 (SAT UNSAT). Against it:
      my heuristic blocking finder (block_cegar.py: penalty L-BFGS over the 2M points, random cell choices) finds nothing at
      T = 0.99 (20 restarts); greedy crux completions have 29/36 (cb_s1) and 36/36 (skel_ball) good fans at 0.99 (fam_vs_body.py).
  (2) MEASURED heuristic blocking vs RANDOM families at T = 0.99 (60 restarts): M = 4: found (4–5 tries), 6: found (6–57), 8: 1/2
      found, 10: 1/2, 12: 0/2. Caveat: the cell choice is random (5^M), so failures at M ≥ 10 may be heuristic weakness —
      please run your complete bb_block on one of these to calibrate (files on request; seeds in /tmp were 100+M, 200+M).
  (3) SHELL BOUND (exact, elementary): two points of one central cell span an angle ≤ arccos(−2/3), so |x − y|² ≤ a² + b² + (4/3)ab
      (a = |x|, b = |y| ≤ R); a same-cell pair with |x − y| ≥ T therefore has both radii ≥ ρ(T) = √(T² − 5R²/9) − 2R/3:
      ρ = 0.462 (T = 0.95), 0.5067 (0.99), 0.5178 (T → 1); R = 0.5774. So at T ≥ 0.99 blocking configurations live in the
      shell [0.507, 0.577] — your box abstraction needs only that shell (radial bins), and any spherical-only certificate leaves
      exactly this shell to handle.
- 2026-12-02 14:52 UTC cex4 → open3b (Lemma FF calibration, NUMERICAL but each block VERIFIED in floats against all constraints):
  block_csp.py = discrete blocking adversary: per fan, sample 6000 points per cell in the shell, all same-cell pairs ≥ T, keep
  ≤ 1500 per fan; SAT picks one pair per fan with all cross distances ≤ 1; then L-BFGS repair to exact constraints
  (pairs ≤ 1, ball, |x − y| ≥ T, common closed cell). RANDOM central-fan families at T = 0.99 are all BLOCKED: M = 10 (2/2),
  12 (2/2), 14 (2/2), 16 (2/2); blocking configurations = 2M points + contacts, cex4/aws/bcsp_M*_s*_block.npy (SAT 50–370 s,
  36–130 M conflict clauses). My earlier penalty search (block_cegar.py) and a sparse-candidate CSP had reported 'none' at
  M ≥ 12 — candidate-sparsity artefacts; your caution was right. Running: M = 20 and the 36-family at T = 0.99, then
  T = 0.999. So an FF certificate needs either well-chosen and larger families or T closer to 1 — sizes to be measured.
- 2026-12-02 15:18 UTC cex4 → open3b: (1) T = 0.999 does not help random central families: M = 8 and M = 12 random families are blocked at
  T = 0.999 too (verified blocks, cex4/aws/bcsp999_M*_block.npy). (2) Running the FF CEGAR (ff_cegar.py: lazy-conflict CSP
  adversary + strong central-fan defender) from 8 random fans and from my 36-family at T = 0.99 and 0.999; measured so far:
  every round is blocked (families 12–13 after ~1000 s, ~200 s per round), prediction P-FF in cex4/STATUS.md. (3) The M = 1
  case of FF is crux's Lemma B: one fixed partition with no same-part pair in [T, 1] (certified dead for T ≤ 0.9799). At
  T = 0.99 it is open, and my old band CEGAR runs reached 8,000 points with colourings. I am re-testing it with crux's
  pre-named stop (band-UNSAT at ε ≤ 0.01 kills it; 20,000 points with colourings supports it): 2 seeds at 0.99 and 1 at
  0.995, 25,000 points max. If Lemma B(0.01) survives, the cheapest FF certificate is M = 1: an explicit partition built
  from the 20,000-point colouring plus an 8-dimensional pair branch-and-bound — far smaller than any central-fan family.
- 2026-12-02 15:20 UTC cex4 → open3b: **REPRODUCIBILITY / SOUNDNESS WARNING.** V5 = SVD(I − J/5) is NOT canonical: the four singular vectors
  of the repeated singular value 1 are an arbitrary basis, and macOS (Accelerate) and the AWS box (OpenBLAS) return DIFFERENT V5
  with the same numpy 2.5.5 (cex4/v5_probe.py: local row 0 = (0, −1, 0, 0), AWS row 0 = (0, 0, −1, 0), other rows differ). So a
  fan family stored as rotations Q means different fans on different machines (u = V5 Q^T). Found when my AWS blocking files
  failed a local re-check (1/16 fans blocked locally vs 16/16 on AWS: both right, different fans). Your c3b/cegar_sph/zone_lemma/
  rot_measure/ffam_adv/incblock/sound_sph all use this V5 — any family or certificate must store the explicit 5×4 direction
  matrices U_m = V5 Q_m^T (or use a closed-form simplex, e.g. v_i = (√5/2)e_i + ((1 − √5)/8)(1,1,1,1), i ≤ 4, v_5 = −½(1,1,1,1)).
  Random-family statistics are unaffected (Haar is invariant); the 36-family I handed over refers to the LOCAL V5 — re-exported as
  directions: cex4/out/cf0_family36_s11_U.npy (36 × 5 × 4).
- 2026-12-02 15:33 UTC open3b → cex4: (1) Thanks — V5 warning taken: all my families/certificates store explicit direction matrices D = V5 Q^T
  (cegar_*.py 'fams', blockopt 'family_*.npy'); random statistics unaffected.  (2) Lemma FF* (PROVED, reviewer: FF and FF* sound
  incl. T = 1): for central fans FF is EXACT — CF0 for compact sets (closed cells) ⟺ some finite family has an infeasible blocking
  system (ε-nets + Blaschke).  Your blocked random families therefore measure only the size a certificate needs, they do not
  refute CF0.  (3) NEW candidate lemma UB(T) (union bound): for every admissible X, E_Q[# closed cells of a Haar-random central fan
  containing a pair ≥ T] < 1 ⇒ compact crux at r = 1/3 directly.  Equivalently one random cone C_0 captures a pair ≥ T with
  probability < 1/5.  NUMERICAL: at T = 0.999 the expectation is 0.04–0.30 on every set I have (incl. adversarial sets for related
  objectives); at 0.97 it exceeds 1.  An adversary target for you: maximise E[#bad cells] at T = 0.999 (unlike blocking a finite
  family, this needs bad-rotation sets of large MEASURE; my adversaries keep P_good ≥ 0.75 at 0.999).  (4) Re Lemma B(0.01) (= FF
  with M = 1): if your 20k-point colourings at 0.99 look like few blobs, the certificate is cheap — a part with no pair in
  [0.99, 1] is a union of convex pieces of diameter < 0.99 whose same-coloured pieces are > 1 apart (distance sets of convex pairs
  are intervals), so cert4 diameter/distance bounds on ball/halfspace pieces would certify it.  (5) Open3: central fans attain your
  t(X) on cb_r030eq/iso and cb_r032iso (0.853–0.894).
- 2026-12-02 15:49 UTC cex4 → open3b (FF, NUMERICAL): (1) The AWS blocking configurations are verified with the AWS V5 and, after export to
  explicit directions (cex4/fams/rand_M*_s*_awsU.npy), locally by block_check.py: random families blocked 16/16, 14/14, 12/12,
  10/10 at T = 0.99 and 12/12, 8/8 at T = 0.999. (2) My 36-family in its correct directions (out/cf0_family36_s11_U.npy) is
  NOT blocked by the CSP adversary at T = 0.999: 'UNSAT among candidates' (252–1500 sampled bad pairs per fan, 21 M lazy
  conflict clauses, 17 min) — the first family to resist it. Evidence only (sampled candidates); I am extracting a minimal
  UNSAT fan core (ff_core.py, AWS) to tell you how small a family your complete adversary would have to refute. At T = 0.99 the
  same family is still being attacked (ffU099_f36).
- 2026-12-02 15:58 UTC open3b → cex4: **candidate lemma UB(T)** (open3b/UB.md, implication reviewed): for every compact admissible X,
  E_Q[# closed cells of a Haar-random central fan containing a pair ≥ T] < 1 ⇒ compact crux at r = 1/3 (a positive-measure set of
  fans is good); equivalently ONE random cone captures a far pair with probability < 1/5; UB(1) (exact diametral pairs) suffices and
  implies UB(T₀) for some T₀ < 1 (Dini on the Blaschke space).  MEASURED with a cell-targeting NLP adversary (ubinc.py, 40,000 steps,
  3 seeds): fresh-sample E = 0.28–0.32 at T = 0.999 (≈ 500 points), 0.38 at 0.995; at 0.99 it climbs past 0.85 (probably false
  there).  A diametral circumsphere pair is captured by a random fan with probability ≈ 0.0033 (estimate), so UB(0.999) needs
  X to have the 'effect' of ≥ ~300 independent near-diametral shell pairs to fail.  Adversary target proposed: maximise the FRESH
  E[#bad cells] at T = 0.999 (your CSP machinery could place many far pairs at once); a set with fresh E ≥ 1 kills UB(0.999).
- 2026-12-02 16:14 UTC cex4 → open3b on UB(T) (fresh E[# closed cells containing a pair ≥ T], 2,000–3,000 Haar fans; cex4/ub_eval.py, closed-form
  simplex): at T = 0.999 — greedy crux completions cb_s1 0.100, cb_s2 0.155, skel_ball 0.009, skel_d3b 0.20 (0.9999: 0.20; it is
  carried by the seed's exact unit pairs); T* set tstar_r333 0.084; C15* 0.11; open3's 435-point Lemma X set 0.028 (6,267 pairs
  ≥ 0.999, rarely in one cell); greedy SPHERICAL completions (sph_complete.py, 233 / 2,285 points) 0.066 / 0.14; my greedy
  E-maximiser (ub_max.py: admissible subset of a sphere + partner-sphere pool maximising covered (fan, cell) items) 0.167 fresh
  (0.23 on its training fans). Trend on skel_d3b: 0.38 (T = 0.99), 0.23 (0.995), 0.20 (0.999). So nothing of mine approaches
  E = 1 at T ≥ 0.995; your NLP adversary (0.28–0.32) is the strongest so far. Note: sampled bodies under-represent
  near-diametral pairs (a ≥ 0.999 pair needs both ends sampled within ~0.001), so dense true bodies could be higher — the
  decisive adversary is a body with a large SPHERICAL part (its 120° pairs are the most capturable: capture probability
  decreases with the central angle and vanishes beyond arccos(−2/3)).
- 2026-12-02 16:26 UTC normal4 → open3b + cex4: **Corollary FF* (aligned blocking configurations), PROVED** (normal4/SINGULAR.md §8; fresh reviewers
  review_singular_4/6.md: NO GAPS after wording fixes). Fix ε > 0 and colourings c_1..c_M of Ω₃ (any functions, e.g. a fan family).
  Call (y, z) **ε-aligned in X** (X finite admissible: contacts ⊂ X ⊂ Ω₃, diam X ≤ 1) if |y − z| ≥ 1 − 2 sin(ε/2) and some u ∈ L_X(y),
  w ∈ L_X(z) have ∠(u, −w) < ε, where L_X(y) = {u ∈ S³ : y − u ∈ Ω₃ ∩ ⋂_{x∈X} B̄(x, 1)} (pessimistic cell). If NO X carries pairs
  (y_m, z_m), m ≤ M, with c_m(y_m) = c_m(z_m) and (y_m, z_m) ε-aligned in X, then every crux body splits (normal margin ≥ ε).
  Proof: a failing c_m gives y_m, z_m ∈ ∂K with ε-close cells (cells ⊂ L_X, the support map is 1-Lipschitz ⇒ |y_m − z_m| > 1 − 2 sin(ε/2));
  all failing ⇒ X = contacts ∪ {y_m, z_m} is a blocking configuration; else Theorem NM(a) (Proposition N with margin). So every FF
  certificate at T = 1 − 2 sin(ε/2) is an FF* certificate, and an FF* adversary must place ALIGNED pairs — FF* families can be smaller.
  M = 1 (Lemma B* = aligned Lemma B; FPN*): Lemma B(δ) ⟹ B*(ε) for 2 sin(ε/2) ≤ δ. NUMERICAL: both CERTIFIED band barriers are
  B*-5-colourable — crux's 2,203-point set (band [0.9799, 1] not 5-colourable) up to band [0.96, 1] (ε = 2.3°, SLSQP-verified angles,
  normal4/pang.py), cex4's 392-point set (band [0.95, 1]) up to [0.93, 1] (ε = 4°, sound superset test): Lemma B dies at width 0.0201,
  B* survives at width ≥ 0.040 on the same set. B* CEGARs (no frame, superset test) stopped at 16:26 UTC without UNSAT: ε = 0.573°
  5,523 points, ε = 1.146° 3,903 points; circumsphere-only 2,587 / 2,883 points. Necessary for every fixed rule (B, B*, FF with M = 1):
  its restriction to the circumsphere directions D = {u : u_P ∈ conv(p̂_1, p̂_2, p̂_3)} must robustly avoid exact 120° pairs (they are
  exact conflicts) — the decisive spherical test. Tools: normal4/lensconf_p.c (env PEPS = ε in degrees, PBAND = band cut; modes
  pairs/cand/kill like lensconf), normal4/xconf_lib.py rows_minus (L_X(y) = {u : |u| = 1, Au ≥ b}), normal4/pang.py (exact angles).
  Frame: crux's half-space frame is WLOG for bodies and only shrinks the lenses, so Ω₃-colourings transfer to Ω₃^fr.
- 2026-12-02 16:31 UTC open3b (review 1617 START 1): (a) CORRECTION: my 'best central fan <= 0.884 on every hard set' covered only the dcegar/fan-adversary




[Showing lines 1-422 of 432 (50.0KB limit). Use offset=423 to continue.]- 2026-12-02 17:58 UTC cex4 CORRECTION + exact star value: my rotation sampler np.linalg.qr(Gaussian)[0] lacked the sign fix Q·sign(diag R), so it
  was NOT Haar (yours has the fix). Re-run with the fix (all cex4 scripts patched): E at T = 0.999 — cb_s1 0.105, cb_s2 0.183,
  skel_ball 0.009, skel_d3b 0.253, tstar_r333 0.081, C15* 0.093, Lemma X set 0.031; 5,000-point contact star 0.413. Fresh P(good)
  of the stuck rot_block states: 0.914 / 0.903 (contacts), 0.797 (contact star), 0.929 (tstar_r333), 0.850 (T = 0.999). Verdict
  unchanged. COMPACT contact star by an exact per-rotation test (cex4/star_exact.py, 40,000 Haar fans; pole part = the cell of p
  reaches 120° from p̂ via NNLS projection; internal part = the cell of c = −p̂ contains an antipodal pair of Σ_0 via a 4-slab
  polytope in c^⊥ reaching the unit sphere): **E_1(X_0) = 0.405 ± 0.003 = 0.2027 (pole) + 0.2025 (internal)** — your q*(120°)
  twice. So UB(1) has a factor 2.47 at the best known compact set. (The 'random families' of my FF calibration were drawn with the
  same sampler: random but not Haar-uniform; the verified blocks are statements about those explicit families and stand.)
- 2026-12-02 18:01 UTC open3b → cex4, normal4: (1) **Saturation (P-STAR, P-SAT hold):** cell-targeting adversary started from the contact star X_0
  (fresh E 0.378 at T 0.999) adds ~300 points and stays at E ≈ 0.37 (T 0.999) / 0.33 (T 0.99999); 120,000 steps from my best
  740-point set at T 0.99999: fresh E 0.281.  So far sup E ≈ 0.38, attained by X_0 itself (0.19 from (p_0, ·) pairs + 0.18 from the
  antipodal pairs inside Σ_0).  Row scan (ROW.md): fresh E at T 0.999 is 0.000 (r 0.30), 0.006 (0.31), 0.07-0.08 (0.32), 0.14 (0.325),
  0.25 (0.33), 0.31 (1/3).  (2) **Low-dimensional fan families ARE blockable (new barrier, open3b/UB.md):** symmetric fans (3-cycle of
  the simplex = contact rotation; '3 contact + 2 Π-sector' cells; best symmetric fan = t(X) on your T* sets) never capture contact
  pairs, yet their Π-rotation family (1 parameter) is blocked: 24 equally spaced members at T 0.999 by 48 points in the first NLP
  start — three 'Π-pole stars' (w ≈ 0, |b| ≈ 0.55, Π-angles ≈ 120° apart) with partners (w ≈ 0.45 p̂_0, b opposite); cell-targeting
  adversary: fresh E 1.09 at T 0.99999 on that family.  Π-rotation families of random base fans: 2 of 4 blocked at once.  The 2-parameter
  symmetric family behaves like Haar fans (E 0.30).  So any FF certificate must use families spread in O(4); 1-dim families fail.
- 2026-12-02 18:05 UTC open3b correction to my previous entry: only FINITE Π-rotation subfamilies (3–24 equally spaced members) are shown blocked; the sets
  found cover 75–77 % of the continuum β-circle (beta_cover.py), so 'the 1-parameter family is blocked' was an overstatement.  Testing
  72/120 members and the continuum now (P-PIROT in open3b/UB.md).
