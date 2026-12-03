WORKING
2026-12-03 13:49 UTC (date -u)
ORCHESTRATOR 1113 (START 2): NEW RULE for Open5 — partition a SEPARATOR of the near-diameter graph, then extend component
colourings subject to boundary lists (list-colouring extension); demand a lemma using five-contact geometry that survives the Petersen
and KKM blockers (R086, R091–R092) as admission tests; no aligned fans, no threshold tuning (T fixed: T = 1 − η, η = 0.01, and T = 1
for exact unit-pair sets). Fan/landscape runs (E4b, E7, rechecks, A8 admission) killed 11:29 and parked with their last values.
ORCHESTRATOR 0813 (START 2 + STOP 2): Open4 band banked (R092); contact-dependent CEGAR stopped (AWS jobs killed 08:31).
NEW SCOPE: Open5 bulk (five contacts, 0.301 < r < r_B, outside SNAP strips): set-dependent colouring not tied to an aligned fan;
exact blockers of R086/R091/R092 as admission tests. Work in Borsuk/agents/t4dep/o5/.

## Open5 — review 1113 rule: SEPARATOR + BOUNDARY-LIST EXTENSION (full account o5/SEP.md; reviewers 13:05, 13:35, 13:55: fixes applied)
RULE SEP-1c: separator = the 5 contacts, PARTITIONED by proximity (contacts < 1/2 apart form one cluster); each cluster gets one anchored
colour, leftover colours are free; every other point x gets the list {free colours} ∪ {anchored colours of clusters with no contact at
distance >= T from x}; extend by list-colouring G_T(K) − contacts (set-dependent).  SEP-1 = five singleton clusters (p_a gets colour a):
"K splits into five parts of near-diameter < T, part a containing p_a".  T = 0.99 fixed (0.97, 0.95 robustness checks only).
Not a fan, no power-diagram/landscape representation required.  LEMMA SEP (conjecture, the proof target): SEP-1c colours every admissible
K of R5 at T = 0.99.
Prediction (named before running: a pool adversary finds an SEP-1 counterexample within 1 h) — held only for near-coincident contacts.
RESULTS (numerical; SAT is exact on the float near-diameter graphs):
 - Admission CERTIFIED (exact arithmetic): SEP-1c colours all 95 exact blockers at T = 99/100 and 19/20 (sep_cert.py, 95/95 both);
   the explicit Petersen list assignment is an exact SEP-1 colouring of the Petersen set at 4 radii r 0.30013–0.31752, both T
   (petersen_cert.py). Numerical: SEP-1's value = unrestricted COL on crux5_r333 0.902784, b0333_610 0.871968, ub_nr0333 0.812218.
 - Exists-forall pool CEGARs (SAT master over ALL admissible subsets of pools of 700–6000 points incl. points near-diametral to 2–4
   contacts): plain SEP-1 colours every subset at 16 configurations at T = 0.99, 11 of 12 at T = 0.97, 8 of 9 at T = 0.95. Its two
   failures have NEAR-COINCIDENT contacts: crux5 configuration (0.044 apart; T 0.97, 548 points, COL 0.735) and E6 (0.093 apart; T 0.95,
   149 points, COL 0.563). SEP-1c (NUMERICAL, no counterexample found anywhere): every pool subset coloured at T = 0.95 at 10 close-contact
   + 8 random + 5 more configurations, at T = 0.97 with 6000-point pools at E1b, nearreg0333, adv036, and at T = 0.93 at E1b, E6, adv036,
   drq03705, nearreg0333. RUNNING: rc00, rc07, al_h1 (0.95), BREADTH97 (9 new random configurations, 0.97).
 - PROVED barrier (exact arithmetic, gadget.py, o5/gadgets/): plain SEP-1 FAILS at T = 197/200 at the crux5 configuration (odd near-
   diametral 9-cycles and parity paths of 2-list points, 13–26-point admissible sets) and at T = 19/20 at E6 (5-point parity paths);
   minimal float cores (sepmin.py) are exactly such 2-list parity structures; 17 gadgets re-checked independently (gadget_check.py,
   incl. exact positive weights). At T = 0.99 no such gadget was found (open). SEP-1c colours every certified gadget set (numerical).
 - PROVED Lemmas W′, W2′ (o5/SEP.md; five-contact geometry, q_F = Σ_{b∈F} λ_b p_b): a point near-diametral to all of F needs
   Λ_F (T² − 2r) ≤ 2√r|q_F|; a near-diametral pair of such points needs Λ_F (T² − 2r) ≤ 2√(r − T²/4)|q_F|. EXACT consequences at
   nearreg0333, fr031, al_h7 (wexact.py): every SEP-1 list has ≥ 3 colours and points with the same 3-list are pairwise non-adjacent.
   Numerical (wcheck.py, 600 type regions): no violation; W2′ proves 186/194 nonempty |F| ≥ 2 regions far-pair-free away from
   near-coincident contacts; four-contact regions exist exactly where a weight ≥ 1 − 2r/T² (crux5, drq03705, E6).
 - Falsified simplifications: SEP-2 (2 nearest contacts: 2-SAT) and greedy GN (outer first, nearest free contact) fail on explicit float
   sets. Patch repairs (patch.py, 7,700 insertions): a blocked new point (135 cases) was repaired by recolouring its near-diametral
   neighbours N(x) in 125 cases, by radius 2 in the other 10; single Kempe swaps repaired none.
 - Petersen set (petersen_adm.py): coloured in all 32 cases; at r 0.3125, T 0.99 it becomes the Petersen list problem (lists {0..4}∖{j,k})
   with an explicit solution.
 - Proved (o5/SEP.md): S0 lists never empty; S1 singleton-list points independent under an explicit inequality; S2 no near-diametral
   K4 below r = 3T²/8 = 0.3675375; S3 minimal counterexample structure (Gallai forest); S4 finite witnesses only with a 2ε loss.
 - EXPERIMENT SEPDEV (named 13:10 before the full run): distance of SEP-1 colourings from the contacts' Voronoi colouring (sepdev.py:
   fewest points not coloured by their nearest contact). Prediction: few deviators (< 10 %), lying near Voronoi walls (median wall gap
   < 1/3 of the set's). Decision: yes ⇒ proof plan = "Voronoi + local wall repair" perturbation lemma; no ⇒ drop Voronoi-based proofs.
   RESULT: mixed — the large low5 sets need no deviation (the Voronoi colouring is already proper at T = 0.99), the 15-point KKM witness
   sets need 2–3 of 10 (20–30 %, all at walls, as every point of those sets is). Neither branch applies cleanly; superseded by TYPE3/W2′.
 - EXPERIMENT TYPE3 (named 13:20 before running): numerical diameter of the type regions Ω_F (points near-diametral to the contacts in F,
   |F| = 3) at T = 0.99 over 20 configurations (typediam.py). Prediction: diam Ω_F < T whenever the contacts of F are ≥ 1/2 apart.
   Decision: holds ⇒ Lemma TYPE3 (same-type 2-list points are independent; kills the parity gadgets that are the minimal SEP-1 failures)
   becomes the proof step to certify; fails ⇒ the SEP-1c proof must handle 2-list parity paths inside one type region directly.
   RESULT: held at 20/20 configurations (the only |F| = 3 regions with diameter ≥ T contain a contact pair 0.044, 0.093 or 0.2005 apart).
   Decision executed: Lemmas W′/W2′ PROVED; they certify TYPE3 exactly at nearreg0333, fr031, al_h7 and 186/194 regions numerically.
 - EXPERIMENT GADGET99 (named 13:30 before running): the minimal plain-SEP-1 failures (sepmin.py) are 2-list PARITY PATHS inside one
   type region Ω_F (|F| = 3, F containing the near-coincident contact pair): E6/T 0.95: 5 points; crux5/T 0.97: 8 points. gadget.py
   builds such paths at T = 99/100 at crux5 and E6 and certifies them exactly. Prediction: realisable at both (Ω_F diameters 0.9968,
   0.9988 > T). Decision: certified ⇒ PROVED barrier "plain SEP-1 fails at the target margin; the separator must be partitioned"
   (clustering necessary, not a patch); not realised ⇒ plain SEP-1 failures need T ≤ 0.97 (record only).
   RESULT: not found at T = 0.99 (best squared slack −0.0035 crux5, −0.032 E6), but CERTIFIED up to T = 197/200 (crux5) and 19/20 (E6):
   record — plain SEP-1 is refuted at margin 1.5 %, not at the target 1 %.
 - EXPERIMENT BREADTH97 (named 13:42 before running): SEP-1c pool CEGAR at T = 0.97 (robustness level), pools 2500, on 9 NEW random
   non-light configurations (o5/rconf2, weights ≥ 0.03, r 0.302–0.3744). Prediction: MASTER UNSAT at all 9. Stop: counterexample or
   all 9 finished / 3 h. Decision: a counterexample ⇒ Lemma SEP fails at the robustness level there (minimise with sepmin.py, certify
   with gadget-type exact check, report); all UNSAT ⇒ breadth evidence recorded, Lemma SEP stays the target.
 - EXPERIMENT HIGHR99 (named 14:02 before running): SEP-1c pool CEGAR at the TARGET T = 0.99, pools 2500, on 6 new random near-regular
   configurations at high r (o5/rconf4: r 0.364–0.365; o5/rconf5: r 0.367–0.369), where W/W2′ are weakest. Prediction: MASTER UNSAT
   at all 6. Stop: counterexample, or all finished / 3 h. Decision: counterexample ⇒ Lemma SEP false at the target (minimise, certify
   exactly, report as barrier); all UNSAT ⇒ high-r evidence recorded.
   RESULT: MASTER UNSAT at all 6 in round 1 — the greedy extension already colours each WHOLE 2130-point pool (no monochromatic far pair):
   near-regular high-r configurations admit a fixed colouring of the sampled region (as Band B suggests). Uninformative: the hard
   high-r configurations are the irregular blocker ones (E6, drq03705, adv036, E1b), where SEP-1c held at T = 0.95 and 0.93.
 - EXPERIMENT DELTA (named 14:10 before running): SEP-1c pool CEGAR at T = 0.97 on configurations with ONE close contact pair just
   below / above the clustering radius δ = 1/2 (o5/pconf, pairconf.py: d = 0.45, 0.55 at r 0.35; d = 0.40, 0.55 at r 0.37). Prediction:
   MASTER UNSAT at all 4. Decision: failure just above δ (pB, pE: pair not merged) ⇒ δ too small, rule change needed; failure just
   below δ (pA, pD: merged) ⇒ merging too aggressive; none ⇒ δ = 1/2 is not a sensitive choice at these configurations.
 - EXPERIMENT CFGADV (named 14:15 before running): configuration adversary for TYPE3 without clustering (cfgadv.py): over ALL
   configurations with contacts pairwise ≥ 1/2 apart (r 0.301–0.3745, weights ≥ 0.02), maximise the pair distance inside a 3-far type
   region Ω_F. Prediction: max < 0.99. Decision: ≥ 0.99 ⇒ build/certify SEP-1c parity gadgets there (gadget.py) — a certified gadget
   refutes Lemma SEP; < 0.99 ⇒ conjecture TYPE3(δ): "contacts pairwise ≥ 1/2 apart ⇒ no near-diametral pair inside any 3-far type
   region" becomes the next proof target (it excludes all 2-list parity gadgets of SEP-1c).
 - DECISION: SEP-1c is the Open5 candidate of the separator/list route; Lemma SEP is the proof target. No computational certification
   route (S4: ~1e8-point nets). Proved so far: lists and type structure (S0–S2, W′, W2′); missing: the colouring step for lists of size
   ≥ 3 on the far graph (far pairs exist inside one-contact type regions), i.e. a global/radius-2 repair or a topological argument.

## Open5 experiments (prediction / stop / decision named BEFORE running; details o5/OPEN5.md, reviewed 09:35: fixes applied)
SHORT ANSWER SO FAR (methodological judgement, not a theorem): among tested rules with finite failure witnesses, single landscapes look
dead in the bulk (E3); finite fan atlases have room (E2, E5): CANDIDATE RULE A8 = 8 fixed rotations of the Procrustes-aligned frame,
frame and apex chosen per K: best blockers found 0.954–0.986 at 35 R5 configurations (aligned frame alone blocked at 26); passes every
exact blocker. But no exact method known to this project excludes an atlas's ≥ 44m-dimensional witnesses, and free rotations have no
finite witness (NW) => the bulk needs an analytic argument or a new exact method for high-dimensional joint-blocking infeasibility.
E1 ADMISSION — DONE (numerical; COL colourings re-checked exactly = exact upper bounds). FAN/PD/COL split all 95 exact blockers (worst
   FAN ≈ 0.905, b0333_610). Prediction (FAN < 0.95) held. Decision: FAN admitted; the blockers only constrain restricted selections.
E2 FINITE-ATLAS CEGAR — DONE: tau_m (best joint blocker found) m=1..10: 1, .993, .986, .980, .964, .967, .952, .953, .951, .951 (E1b);
   .968 (fr031 m 9); .969 (nearreg0333 m 10); 32-start rechecks (first batches) no stronger. 2-frame atlases: best of 40 relative
   rotations .993–1.000 after recheck (atlas2opt.py) => >= 3 frames needed. Prediction (tau >= .99 at m = 10) not supported. Named
   decision (tau <= .97 => fund certification) triggered, but no exact method is known (OPEN5.md short answer 5).
E3 SHIFTED LANDSCAPES — DONE. Lemma KKM′ (PROVED, reviewer checked): continuous contact-determined landscape + shift per K fails with
   closed classes iff a <= 10-point witness exists. CEGAR (frame + 30/80 RBF): candidate witnesses ≈ 1 against every tested landscape
   (23–40 rounds). Prediction (dead) held. Decision: parked in the bulk.
E4 EXACT REFUTATION OF ALL LANDSCAPES (e4_smt.py: pool of exact points, witness family, z3 learner over arbitrary g + shifts; UNSAT =>
   every 'argmax g_k(x) + beta_k(K)' rule has a monochromatic pair >= T = 0.97 on one witness set; e4_verify.py = exact geometry +
   cvc5 re-check). RUNNING at nearreg0333, fr031, bulk0333: 47–51 witness sets on 69–80 points, still SAT (incremental z3).
   Stop: 13:00 UTC or z3 > 30 min per round. Decision: UNSAT => exact NOGO for the whole single-landscape class at that configuration
   (margin < 3 %); still SAT => E3 stays numerical.
E5 TRANSFER — DONE: A8 (from E1b) <= .986 at 35 configurations (mean .967); the nearreg0333 atlas <= .996. Named decision: neither
   'uniform at .98' nor 'local at .99' => E7 (multi-configuration CEGAR, atlas_multi.py, 12 configurations, m 8 -> 14) RUNNING.
E6 CONTACT-FREE ATLAS near r = 0.3 — DONE: tau_2 = 1 at r .302/.305/.31; tau_6 .983/.986/.990. PARKED as named (margin < 2 %).

## Open4 (banked as R092; history)
Last Open4 result before the stop (GAPS.md): literal T4 family PROVED to fail at every regular configuration with r ∈ [1/3, 0.35542]
(t4bb2.py + independent t4bb2_check.py: OK); certified to work there for r ∈ [0.35797, 0.369] (t4pd cells mode, C = −0.221).
Goal reviewer (07:00, again): INCOMPLETE. Tested whether NON-CONVEX contact-dependent rules beat the polyhedral optimum
(rulecegar.py, surgery.py, surgopt.py; GAPS.md): no — every search returns to it (regular 0.355: 1.00144; regular 1/3: 1.0071 with
≤ 80 pieces); at the regular 0.355 optimum every critical endpoint is ≥ 1.00144 from every other part. Stop trigger reached early.
Node: Open4 top, contact-dependent T4 family. Goal reviewer (05:42): INCOMPLETE — gaps (1) r₁ ≤ 1/3, (2) proved failure map.
Both gaps worked 05:45–07:00 and PARKED with numerical scope (GAPS.md): (1) unreachable for polyhedral contact-dependent rules
(best rules ≥ 1 at r ≤ 0.355); (2) a certified barrier needs ≥ 10⁴ points because the best rules miss 1 by only 0.03–0.84 %.

CLAIMS
1. **T4Rule (365/1000) — PROVED IN LEAN.** T4P.T4Rule_365 : Settle4.T4Rule (365/1000) (lean/T4PFinal.lean; axioms propext,
   Classical.choice, Quot.sound + 30 native_decide, one per cone certificate). Route: **Settle4.borsuk4_iff_open_365 :
   Borsuk4 ↔ Open3 ∧ Open4 (365/1000) ∧ Open5 (3/8)** (lean7's Settle4.band5, L7F.P7Rule_759; replaces borsuk4_iff_open_38_final,
   which had Open4 (369/1000)). AWS build rc=0, 34 modules (aws/lean/). Reviewer R3 (review/R3_lean365.md): OVERALL NO GAPS.
2. **Theorem B(0.365) — CERTIFIED** three ways (t4pd.c intervals; exact_check.py, reviewers R1/R2 no gaps; exact_check2.py in the
   Lean semantics, 30/30 OK, 496,480 leaves) and by the Lean checker (same leaves; data sha256 aws/lean/DATA_SHA256.txt).
3. **Polyhedral and coloured (≤ 80 pieces) contact-dependent rules below ≈ 0.357 — PARKED (numerical map, GAPS.md).** Best max part diameter (current
   library, AWS cs3/cs4, 24 runs, K = 5–20 pieces): regular 1/3 1.0074, 0.35 1.0084, 0.355 1.0014, 0.36 0.9944; short edge
   0.3343–0.355 plateau 1.0000 ± 3·10⁻⁴, 0.36 0.99956, 0.3625 0.99542, 0.365 0.98852; all 15 shapes tested at r = 1/3 (6 structured + 9 random, cfgscan.py) ≥ 1.0000.
   The literal T4 family (cap depth + power shifts) equals the best power diagram at the regular configuration. So contact-dependent
   polyhedral rules cannot reach 1/3 or ub38's 0.354; the band [0.354, 0.357] needs set-dependent methods. Reopen: a family that beats
   1.0014 at regular r = 0.355 (curved walls, configuration-dependent sites), or a shape with convex optimum ≥ 1.05.
4. **Barrier for convex parts — attempted, not obtained (PARKED).** tilecegar.py (exact points, far + Radon/Kirchberger clauses,
   CEGAR; claim if UNSAT: every 5-partition of Ω into convex sets has a cell with two points at distance exactly 1 ⇒ every
   contact-dependent rule with convex parts fails there): satisfiable after 500–830 points / 2·10⁵ Radon clauses (regular 1/3,
   0.347, 0.355; exact short-edge shapes cfg/short_q*.txt). Non-convex repairs (richpd.py) gave no improvement.
   Note: earlier cs1/cs2 maps agree with cs3 on optimum values; some individual stored cs1 rules re-evaluate higher (older solver).

FILES (Open5 scope: Borsuk/agents/t4dep/o5/)
- Notes: o5/SEP.md (rule SEP-1c, Lemma SEP, evidence, proofs S0–S4), o5/OPEN5.md (Lemma KKM′, admission E1, atlases E2/E5, landscapes E3).
- Separator/list tools: sep.py (SEP-1/SEP-1c analysis), sepval.py (rule values vs COL), sep1_cegar.py (exists-forall pool CEGAR; env
  SC_MERGE, SC_KNEAR, SC_GENERIC), sepadv.py, sepgreedy.py, gn_adv.py, tmpl.py, patch.py, sepc.py, ftypes.py, sepstruct.py, typediam.py,
  petersen_adm.py, randconf.py + rconf/ (random bulk configurations).
- Fan/landscape tools (parked): blockers.py (95 exact blockers), adm.py, adm_summary.py, atlas_cegar.py, atlas_adv2.py, atlas_admit.py,
  atlas_transfer.py, atlas2opt.py, atlas_recheck.py, atlas_multi.py, a8_admit.py, kkmrule.py, e4_smt.py, e4_verify.py, e8_frames.py,
  ext/ (copies of open5's kkm_atlas.py (contact count generalised), kkm_block.py, geom5.py).
- Results: aws/o5adm, o5ac, o5tr, o5kr2, o5free, o5e4b, o5s1, o5s1b, o5s1c, o5s2, o5t95, o5sc, o5sc95, o5sc95b, o5big, o5rc (jsonl/out;
  *.npy counterexample sets are gitignored).
FILES
lean/: T4PRed.lean, T4PChk.lean, T4PAsm.lean, T4PFinal.lean, T4PC_07.example.lean.txt, gen_mods.py, lean_cert.py, aws_lean.sh, LEAN.md.
  Data (215 MB, not committed): AWS ~/l7lean/t4p/data, Borsuk/.scratch/t4lean/data; sha256 aws/lean/DATA_SHA256.txt.
Certificates/engine: t4pd.c, exact_check.py, exact_check2.py, cover_check.py, aws_exact.sh, band.py, BAND.md, ENGINE.md, aws/band0365.
Gaps: GAPS.md; tilecegar.py, mkcfg.py, cfg/short_q*.txt, cfgscan.py, richpd.py, t4fam.py, rulecegar.py, surgery.py, surgopt.py;
  aws/tcg, tcg2, cfg, cs3, cs4, rc.
Reviews: review/R1_band0365.md, R2_band0365.md, R3_lean365.md. Earlier map/tools: pdcf.py, cpd.py, cpdsearch.py, ruleopt*.py,
  hullcover.py, jointmult.py, tilemip.py, tilebar.py; aws/cs1, cs2, band03625b, tilemip.

SUGGESTED LINES (Open5, this scope; Open4 lines below are already banked in R092)
- TREE (Open5 bulk, separator/list route, review 1113): "Rule SEP-1c — separator = the five contacts partitioned by proximity (< 1/2),
  one anchored colour per cluster + free colours, boundary lists, list-colouring extension of G_T − contacts (set-dependent). Passes all
  95 exact blockers and the Petersen set; colours every admissible subset of 700–5000-point pools at ~30 configurations (T = 0.99, 0.97,
  0.95); equals unrestricted colourings on the hardest known sets (NUMERICAL). Proof target: Lemma SEP — agents/t4dep/o5/SEP.md".
- LEDGER tool (PROVED, reviewed): "Lemma KKM′: a rule colouring x by argmax_k g_k(x) + β_k(K) (continuous contact-determined g, shift chosen
  per K, closed classes) fails on K iff one shift puts a far pair in each class: ≤ 10-point witnesses — agents/t4dep/o5/OPEN5.md".
- NOGO (NUMERICAL): "single shifted landscapes in the Open5 bulk (fans/power/curved diagrams with apex or weights per K): witnesses ≈ 1 against
  every tested landscape at fr031, nearreg0333, E1b; 2-frame fan atlases blocked at ≥ 0.993 — agents/t4dep/o5/OPEN5.md".
- NOGO (NUMERICAL): "list-colouring shortcuts of SEP-1: two nearest contacts per point (2-SAT) and greedy nearest-anchor colouring fail on
  explicit float sets; plain SEP-1 fails when two contacts are near-coincident (0.044 / 0.093 apart) — agents/t4dep/o5/SEP.md".
- TREE (NUMERICAL, record only): "finite fan atlas A8 (8 rotations of the aligned frame, apex per K): best blockers ≤ 0.986 at 35 R5
  configurations; no exact method for its 44m-dimensional witnesses — agents/t4dep/o5/OPEN5.md".
SUGGESTED LINES (Open4)
TREE (Open4): "Top of Open4 lowered 0.369 → 0.365 in Lean: T4P.T4Rule_365 (t4dep; contact-frame 5-site power diagrams on 30 Kuhn
  cone-simplices, 496,480 certificate leaves, 30 native_decide). Route: Settle4.borsuk4_iff_open_365 : Borsuk4 ↔ Open3 ∧
  Open4 (365/1000) ∧ Open5 (3/8)."
LEDGER: "2026-12-03 t4dep: T4Rule (365/1000) Lean-proved (Borsuk/agents/t4dep/lean/T4PFinal.lean, reviewer R3 no gaps); route
  theorem borsuk4_iff_open_365 replaces borsuk4_iff_open_38_final."
NOGO (parked, numerical scope): "Contact-dependent rules made of power-diagram pieces (convex, and non-convex coloured with ≤ 80
  pieces; literal T4 family = optimum at the regular shape): best max part diameter ≥ 1 for r ≤ 0.355 (regular 1.0014–1.0084, short
  edge plateau 1.0000); at the regular 0.355 optimum no local non-convex change helps. They cannot reach 1/3 or 0.354. Certified
  barrier out of reach (margins ≤ 0.84 %). Reopen: a family (e.g. curved walls) beating 1.0014 at regular r = 0.355."

