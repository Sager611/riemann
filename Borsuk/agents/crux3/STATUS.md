WORKING
2026-12-03 04:33 UTC (date -u) — FOCUS (orchestrator review 0413): genuinely SET-DEPENDENT Open4 rules at the REGULAR configuration crux4 (r = 1/3;
equivariant covers fail, R077; fixed rules < 5.001 % (B95) and < 3.001 % (band 0.97), any rule ≤ 9.94 % (886-point certificate)):
a rule whose choice depends on K with a uniform margin, tested against the exact adversaries. Candidate: CF0₄ (central simplex fan,
rotation chosen per set). First question: is its margin at crux4 above the fixed-rule ceilings (3 %, 5 %)?
Node: Open4 (m = 4, 0.3 ≤ r < 0.369; since t4dep's Lean T4Rule(365/1000) the open row is 0.3 ≤ r < 0.365). Scope (reviews 0820, 1218, 1617 + orchestrator notes): set-dependent, symmetry-breaking rules
tested against exact admissible adversaries over the whole row incl. degenerations; quantitative margins valid over the FULL parameter
space; shared target with low5 (SHAPES.md); exact UB adversaries for agents ub and ub38 (ub_exact/). Margin η: monochromatic distances
≤ 1 − η (Lean MarginCol).

HEADLINES
0. REGULAR CONFIGURATION crux4 (review 0413; REG.md): set-dependent CF0₄ (central fan, rotation per set) splits every exact crux4
   adversary with margin ≥ 7.9 % (numerical; certified 886-point obstruction: t_CF 0.9205 vs certified any-rule ceiling 9.94 %),
   while every fixed rule has margin < 3.001 % (certified). Proof obligations: P_good(T) > 0 at T ≈ 0.95 (beats fixed rules; the
   first-moment union bound fails there) or E₁ < 1 (some margin, via L13/compactness). Finite families (≤ 8) and pole fans fail here.
1. PROVED (Lean; rc 0; axioms propext/Classical.choice/Quot.sound; defs identical to lean6/Route6.lean; reviewer: faithful stronger
   sufficient target): lean/FiniteMargin.lean — Open3 ⟸ Open3Fin η, Open4 r₄ ⟸ Open4Fin r₄ η, Open5 r₅ ⟸ Open5Fin r₅ η (η > 0).
2. CERTIFIED UNIFORM CEILINGS (CEILINGS.md; exact rationals; kissat + drat-trim VERIFIED; independent cert4u_check VERIFIED; logic
   reviewed CORRECT). One finite Open4 set with a non-5-colourable far graph {d ≥ T} refutes Open4Fin(r₄, η) for η > 1 − T, r₄ > R²:
   - r = 3/10 (regular contacts): 3,977 points at 8799/10⁴ ⇒ false for η > 0.1201, every r₄ > 3/10 (Θ6, 2026-12-02);
   - r = 1/3 next to the three-contact degeneration (weights 0.323/0.333/0.333/0.0099): 1,206 points at 9094/10⁴ ⇒ η > 0.0906, r₄ > 1/3;
     along a two-parameter family reaching the degeneration (family lemma reviewed): 11.31 %; crux4 (regular): 886 points at 9006/10⁴;
   - r = 73/200 (short-edge vertex): 2,763 points at 8799/10⁴ ⇒ η > 0.1201, r₄ > 73/200 (Θ7);
   - Open3 by-product: Open3Fin(η) false for η > 0.0956 (418 points, type-3 crux, Q(√3) sign tests).
   With ub's Theorem M1-T (margin 1 − √0.999 ≈ 5·10⁻⁴ for r ≤ 0.301, contact-free): on the bottom slice 3/10 ≤ r ≤ 0.301 the optimal
   uniform margin lies in [5·10⁻⁴, 0.1201] — two-sided over the full parameter space of that slice.
3. FIXED-RULE BARRIERS (per-configuration maps = band colourings of the outer body; equivalence proved and reviewed):
   - uniform over Open4: margin ≤ 1 − 0.999·0.9799 = 2.108 % (Θ1; crux's DRAT-verified type-3 band certificate, CNF regenerated with
     matching sha256, shrunk by 999/1000 into an exact near-degenerate Open4 configuration; rerun kissat + drat-trim VERIFIED; reviewer
     CORRECT WITH MINOR FIXES, applied);
   - regular configuration r = 1/3: B95 (< 5.001 %), band 0.97 (< 3.001 %; 2,200 points) and sphere-only band 0.97 (2,482 points on
     the circumsphere) — all CERTIFIED with independent checks; K6 (colourings of fixed classes fail; CERTIFIED); C1 (T_d-equivariant
     relaxed covers ≥ 1.009; CERTIFIED).
4. SET-DEPENDENT RULE CF0₄ (central simplex fan at the circumcentre, Haar rotation chosen per set), numerical on EXACT sets:
   - best central fan ≤ 0.924 on every certified obstruction (0.879 at r = 3/10): CF0₄ at 0.95 unrefuted;
   - UB₄ — best E₁ found (fresh 20k-rotation estimates, exact unit pairs): 0 (r = 0.3), 0.015 (5/16), 0.05 (0.32), 0.21 (1/3, inside the
     regime), 0.31 (0.34), 0.35 (0.345), 0.48 (0.35), 0.49 (0.355), 0.57 (0.36), 0.69 (0.365), 0.762 (0.368, 20,000-rotation search; 0.730 at 0.3689).
     The closure of the regime contains open3b's X₀ (E₁ ≈ 0.40 at 1/3): no Open4 set at r ≤ 1/3 contains a unit equilateral triangle
     (reviewed). Room ×2.5 at r ≤ 1/3 (closure), ×1.31 at the top. E(0.99) ≤ 0.958; E(0.97) ≈ 1.0–1.2 for r ≥ 0.35;
   - negatives (numerical): X-free cellwise bound 3.1–4.7 at r ≥ 1/3; per-contact star accounting Σ F_k crosses 1 at r ≈ 0.348 (the
     top adversaries are four balanced partial stars, each at ≈ 55 % of its X-free F_k); contact-ALIGNED rotation measures are worse than
     Haar (E₁ = 1.03 with 14 points at α = 10°, r = 0.368); random apex shifts raise E₁ (circumcentre apex is best); Lenz arcs and
     triangle moves do not help the adversary.
5. SHARED TARGET (SHAPES.md, reviewed): ub's M1-T removes EVERY Open4 shape with r ≤ 0.301 (explicit margin ≈ 5·10⁻⁴); nothing proved
   removes a shape in 0.302 < r < 0.369 (T4's explicit 1/256 starts at 0.369); UB(1) on (1/3, 0.369) (ub38) and on (0.302, 1/3]
   (ub/cap) would remove every shape (with compactness).
7. PROVED (lemmas.md L13, reviewed CORRECT WITH MINOR FIXES): hybrid compactness lemma — fixed fans F_i(X) continuous on a compact
   family 𝒦; if E₁ < 1 on REST = {X : every F_i has a same-cell pair at distance ≥ 1}, then every X ∈ 𝒦 is split with one uniform
   margin η > 0 by some F_i or by a rotated central fan. With the pole fans (ub38) the Open4 top needs E₁ < 1 only on two-sided sets
   (numerically ≤ 0.60 vs ≤ 0.79 for all sets; m4_structure §K).
6. PROVED and LEAN-CHECKED (lemmas.md L12, reviewed CORRECT WITH MINOR FIXES; lean/ContactWeight.lean: contact_weight_lb,
   contact_weight_pos; rc 0; standard axioms): for m = 4 contacts and r > 1/3 every contact weight is ≥ s/(1+s),
   s = √(1 − 1/(3r)) (0.214 at 0.36, 0.2369 at 0.3689, 1/4 at 3/8 ⇒ only the unit regular tetrahedron); for m = 5 the analogue holds
   only above 3/8. Above 1/3 Open4 has no degenerations; the short-edge vertex (weights 2r − 1/2, 1 − 2r) nearly attains the bound.

FOR AGENT t4dep (configuration-dependent T4 rules = fixed rules per configuration): every fixed rule is a band colouring of the outer
body (proved, m4_structure §H). Certified ceilings for fixed rules: ≤ 2.108 % at the near-degenerate configuration r = 1/3 (Θ1; fourth
weight 0.0099 — by continuity, configurations just above 1/3 near the degeneration allow only ≈ 2 %; L12 gives the weight floor
s/(1+s), s = √(1 − 1/(3r))); < 3.001 % at the regular crux4 configuration (band 0.97, 2,200 points; also on the circumsphere alone,
2,482 points). Re-usable: band4.py (band CEGAR: decides "some fixed rule has margin ≥ 1 − T at this configuration" on samples),
cert4.py / cert4_check.py (exact certificates), CEILINGS.md.
FOR AGENT ub38 (1/3 < r ≤ 3/8): ub_exact/README.md, top section — exact Open4 sets above 1/3 with fresh E1/E(0.99)/E(0.97), the E1
profile, anatomy and E1 split (stars vs non-star pairs), the per-contact star bound, L12, and the aligned-measure negative.
FOR AGENT ub: the same files (all re-checked by ubx_check.py, R2 ∈ [3/10, 369/1000)); certified obstruction sets cert/um_*.json.

RUNNING (AWS) + PREDICTIONS
- (2026-12-03 05:30 UTC) FAN-SAT at crux4 (fansat.py): can an admissible subset of a rich pool (886-, 238-, 168-point certified sets, six E_T-greedy
  sets, 3,000 random near-sphere points of Ω) defeat EVERY central fan at threshold t? SAT over the pool with a CEGAR on rotations.
  t = 0.92 (sanity: the 886-point set has t_CF 0.9205, so SAT expected), 0.93, 0.94, 0.95. PREDICTION: SAT at 0.92, UNSAT at 0.94
  and 0.95 (pilot: a 702-point pool is UNSAT at 0.93 against 50 random rotations). Decision: UNSAT at 0.95 on a rich pool = strong
  numerical evidence that CF0₄'s margin at crux4 exceeds 5 % (beats every fixed rule); SAT = CF0₄ < 5 % there. STOP: runs end.
- DONE 2026-12-03 05:28 UTC: CF0₄ AT crux4 (REG.md) — prediction HELD on all tests: t_CF ≤ 0.9205 on every exact crux4 adversary (certified
  886-point obstruction 0.9205; greedy E_T sets 0.75–0.85; P_good(0.95) ≥ 0.073) ⇒ CF0₄ keeps ≥ 7.9 % margin on every tested set, above
  the fixed-rule ceilings 3.001 % / 5.001 % and within 2 % of the any-rule ceiling 9.94 % (numerical). UB(0.97) fails (E 1.26), so the
  union bound cannot certify more than ≈ 1–2 % here: beating fixed rules needs a P_good-type argument. A fan-targeted lift (fanlift.py)
  did not raise t_CF. Pole fans fail X-free at crux4 (north cell 1.035). famH (finite families at the top): killed after 2 h, inconclusive.
- DONE 2026-12-03 02:06 UTC: FAMILY RE-CHECK — prediction HELD: 1,000-try searches block both "unblocked" CEGAR families (crux4 |F| = 8:
  t = −0.025; short-edge 0.365 |F| = 7: t = −0.028). Finite families of ≤ 11 fans are blockable at every configuration tested.
- DONE 2026-12-03 02:51 UTC: REST SIZE vs FAMILY SIZE — prediction FAILED at the top: with CEGAR fans tailored to small blocking sets, the rest's
  E1 does not drop at short-edge 0.368 (|F| = 2: 0.51 / 0.50; |F| = 5: 0.53 / 0.52) and drops slowly at crux4 (0.20 → 0.15 → 0.13 at
  |F| = 2, 5, 7). Fans that kill small blocking sets do not kill the large rest sets.
- DONE 2026-12-03 03:14 UTC: E1-CEGAR — prediction FAILED: answering the worst rest set by its best fan does not lower the rest's sup E1:
  short-edge 0.368: 0.599 → 0.514 → 0.475 → 0.542 (|F| = 2…5); regular 0.36: 0.504 → 0.515 → 0.491 → 0.490. The two-sided rest keeps
  E1 ≈ 0.5: the pole-fan hybrid (room ≈ ×1.66–2) is the best fan-based reduction found.
- (2026-12-03 03:14 UTC) HEAVY RE-CHECK of two CEGAR families that stopped with a clear gap: short-edge r = 0.3689, |F| = 8 (min t = +0.0273) and
  short-edge 0.365, |F| = 9 (+0.0257) — 6 × 1,500 tries each with new seeds. PREDICTION: blocking sets are found for both (60 %).
  Decision: if not, these are candidate UNBLOCKABLE finite families at the top of the row (a set-dependent rule with a uniform margin
  and no union bound, L13 with REST = ∅) — next: margin version, robustness, certification study. STOP: the 12 runs end.
- DONE 2026-12-03 00:52 UTC: HYBRID RULE TEST — prediction HELD: sets defeating both pole fans (36 exact sets grown from exact witness quadruples,
  6 configurations) have fresh E1 ≤ 0.601 (short-edge 0.365: 0.528; 0.368: 0.601; 0.3689: 0.601; regular 0.36: 0.589; regular 0.35:
  0.444; random shape 0.367: 0.581) vs plain maxima ≈ 0.69–0.79 (polar stars): the hybrid needs UB only with room ≥ ×1.66.
- (2026-12-03 00:52 UTC) FINITE-FAMILY CEGAR (famblock.py; set-dependent rule = first fan of a finite family F that splits X; F starts with the two
  pole fans; continuous SLSQP adversary seeks one unit pair per fan in one cell, all mutually ≤ 1; each blocking set is answered by
  its best central fan). Local pilot at short-edge 0.365, 60 tries/round: blocked at |F| = 2, 3, 4, 5; at |F| = 6 no blocking set
  (best attempt needs cross distance² 1.0013 — marginal; an artefact of 60 tries: with 400 tries/round the AWS chains block
  |F| = 7 (short-edge 0.365, crux4), 8 (regular 0.36), 9 (near-degenerate) by 01:08 UTC, min t −0.01 … −0.07). AWS: 400 tries/round, up to 25 rounds, configurations short-edge 0.365
  (2 seeds), 0.3689, regular 0.36, crux4 (r = 1/3), near-degenerate. PREDICTION: every chain stops (no blocking set in 400 tries)
  at |F| ≤ 12. Decision: if yes, "finite family + selection" is a concrete certifiable set-dependent rule (per-configuration
  certificates à la dr5/t4dep; margin version next); if the adversary still blocks |F| = 20, the route is dead at this resolution
  (as open3b found for Open3). STOP: chains end.
- (2026-12-03 00:08 UTC) DEEP WARM-STARTED SEARCH at the top (ub4x START = the 0.762 set, 40,000-rotation search sample, LNS=40, 4 seeds,
  R² = 46/125). PREDICTION: best fresh E1 ≤ 0.80. Decision: if > 0.85, the top of Open4 is near-critical for UB(1) (tell ub38).
  STOP: runs end.
- DONE 2026-12-03 00:08 UTC: LESS OVERFITTING (20,000-rotation search sample, 4 seeds, r = 0.368) — predictions HELD (best fresh E1 0.762 ≤ 0.77;
  search-vs-fresh gap 0.01–0.026): fresh E1 0.720–0.762; E(0.99) up to 0.958. ub38's target at the top of Open4: sup E1 ≳ 0.76
  (room ≤ ×1.31); UB(0.99) is nearly tight there.
- DONE 2026-12-02 23:45 UTC: LONGER TOP SEARCH (LNS=80, 8 runs) — prediction ≤ 0.78 HELD: fresh E1 0.67–0.737 (search samples 0.72–0.79: the
  6,000-rotation search sample overstates by ≈ 0.05). Best 0.737 (ub_exact/open4_short0368_E1exact_best.json). Saturating:
  0.715 → 0.730 → 0.737 for LNS 10 → 30 → 80.
- DONE 2026-12-02 23:22 UTC: LONG TOP SEARCH (ub4x LNS=30, 8 runs at R² = 46/125 and 3689/10⁴) — prediction ≤ 0.76 HELD: fresh E1 0.61–0.730
  (best 0.730 at both radii, exact sets in ub_exact/*_long.json); E(0.99) up to 0.914. ub38's bound must beat ≈ 0.73–0.75.
- STOPPED (orchestrator 0012: no further endpoint ceilings): grow-and-lift at r = 3/10 (reached UNSAT at 0.8764, not certified).
- STOPPED: deep warm-started UB search (40k rotations; search E1 0.776 ≈ ub38's polar stars 0.766 at short-edge 0.368).

DONE SINCE 18:40 UTC (predictions): Θ1 [held]; Θ6 [held after "STALL at 0.86" FAILED]; Θ7 [held]; band/sphere 0.97 independent checks;
ub4x LNS [held]; shape scan [held]; top of the row and 0.373 [held]; E1 profile 0.34–0.355 [all five held]; sphere-only pools > 0.8
[FAILED]; densify; triangle moves; Lenz; aligned measures; X-free and per-contact star bounds; L12; SHAPES.md and ub_exact reviewed.
Decided thresholds (stated in advance): Θ1, Θ2 (η = 15 %), Θ3 (10 %), Θ6, Θ7 YES; Θ4 (8 %) measured stall at 0.9095; Θ5 (5 %) not reached.

SUGGESTED NOGO / LEDGER LINES
- Open4 uniform margins: Open4Fin(r₄, η) false for η > 12.01 % already for r₄ > 3/10, for η > 9.06 % when r₄ > 1/3 (certified); with
  ub's M1-T the optimal margin on r ≤ 0.301 lies in [5·10⁻⁴, 0.1201]. Open3Fin false for η > 9.56 % (certified).
- Fixed (per-configuration) rules over Open4: margin ≤ 2.108 % (certified by reduction); at r = 1/3: < 3.001 % (certified), also on the
  circumsphere alone; colourings of fixed classes impossible (K6); T_d relaxed covers ≥ 1.009.
- UB variants (numerical): cellwise X-free bound fails at r ≥ 1/3; per-contact star accounting fails above r ≈ 0.348; contact-aligned
  rotation measures fail (E₁ ≥ 1 at α = 10°). CF0₄/UB₄ with Haar: no refutation (best E₁ found 0.762 across the row).

FILES: CEILINGS.md, m4_structure.md (§A–J), SHAPES.md, lemmas.md (L0–L12), lean/FiniteMargin.lean (+ FINITE_MARGIN.md, axioms,
defcmp.py), lean/ContactWeight.lean (+ axioms), cert/ (um_*.json incl. um_reg03_085/086/088 and um_short0365_088, u3_*.json, k6_exact.json, sym_third_1009.json; DRAT
files deleted, regenerate with the scripts), ub_exact/ (README.md); scripts cert4u.py, cert4u_check.py (--symbreak), cert3u.py,
cert3u_check.py, lift.py, growlift2.py, ub4.py, ub4x.py, tri4.py, exactify.py, ubx_check.py, measureE.py (ALIGN), anatomyE.py,
densify.py, efree.py, starbound.py, lenz.py, shapescan.py, alignfan.py, evalcf.py, band4.py, cert4.py, cert4_check.py, transport.py,
transport_check.py, k6exact.py, k6check.py, mk_inst4.py, mk_anchor.py.
