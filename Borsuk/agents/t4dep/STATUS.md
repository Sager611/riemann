DONE
2026-12-03 16:37 UTC (date -u)
CLAIM (review 1613 scope): the five contacts force only VERTEX-level restrictions on the residual (Lemma R: non-empty lists, short
lists only at heavy contacts, same-list short vertices independent, BIP₀ — PROVED, Lean for W′/W2′/S0/BIP₀); no contact-specific
restriction on residual COMPONENTS emerged on the 95 exact blockers + Petersen ⇒ SEP-1c PARKED (not refuted). Next step: none in
this scope; reopen trigger in the 1613 block below.
ORCHESTRATOR 1613 (START 3): refocus on what FIVE CONTACTS buy — the separator must force a restriction on the residual components
that fails without the contacts; state it as a lemma, test it on the Petersen and KKM blockers (R086, R091–R093); if none emerges, park
SEP-1c (DONE). Generic list extension is open3b's bet. SEP-1c evidence runs stopped 16:20 (LOWT2 E5/bulk0333/rh02, CALIB crux5 0.85,
BREADTH97 rc03: undecided — solver limit, not a failure).
ORCHESTRATOR 1113 (START 2): NEW RULE for Open5 — partition a SEPARATOR of the near-diameter graph, then extend component
colourings subject to boundary lists (list-colouring extension); demand a lemma using five-contact geometry that survives the Petersen
and KKM blockers (R086, R091–R092) as admission tests; no aligned fans, no threshold tuning (T fixed: T = 1 − η, η = 0.01, and T = 1
for exact unit-pair sets). Fan/landscape runs (E4b, E7, rechecks, A8 admission) killed 11:29 and parked with their last values.
ORCHESTRATOR 0813 (START 2 + STOP 2): Open4 band banked (R092); contact-dependent CEGAR stopped (AWS jobs killed 08:31).
NEW SCOPE: Open5 bulk (five contacts, 0.301 < r < r_B, outside SNAP strips): set-dependent colouring not tied to an aligned fan;
exact blockers of R086/R091/R092 as admission tests. Work in Borsuk/agents/t4dep/o5/.

## Open5 — review 1613: WHAT DO FIVE CONTACTS BUY? (residual restriction test)
EXPERIMENT RESID (named 16:22 before running; residual.py on all 95 exact blockers + the Petersen set at T = 0.99, 0.95 and at the
set's tight level v + 0.003, v = its COL value). Candidate restriction (stated as Lemma R, o5/SEP.md): with the contacts as separator,
(R1) residual lists are short only at heavy weights (W′) and (R2) residual vertices with the same list of size ≤ 3 are pairwise
non-adjacent (W2′ where its inequality holds). Measured: (a) R2 violations with the contacts; (b) the same with a GENERIC 5-point
separator (5 non-contact points of K, 3 choices) — "fails without the contacts"; (c) the list-degenerate core (iteratively delete x with
deg < |L(x)|; the minimal-counterexample structure S3 lives there): its size and list sizes, versus the no-contact 5-core.
Prediction: R2 holds with the contacts and fails for generic separators, but the cores at tight levels consist mostly of vertices with
|L| ≥ 4, where R1/R2 say nothing. Decision: cores dominated by |L| ≥ 4 ⇒ the contacts restrict no residual component where colouring is
hard ⇒ park SEP-1c (DONE; generic list extension = open3b's bet); cores dominated by short lists with R2-structure ⇒ state the
component restriction as the lemma and continue.
RESULT (16:36; details and per-family table in o5/SEP.md, first section; reviewer 16:34: fixes applied). T = 0.99: with the contacts
no residual vertex has an empty list (control: 13 of ≈ 23,082 exposures) and no two adjacent short-list vertices share a list (control:
32 in 20 of 291 draws) — Lemma R holds and is contact-specific. But cores are nonempty in 65 of 97 sets (15,509 vertices, 879,006
edges), 67 % of core vertices keep ≥ 4 colours, every core edge is of a kind Lemma R does not address (different lists or ≥ 4 colours),
residual odd cycles are as frequent as in the control (all components bipartite: 18 of 97 sets vs 56 of 291 draws), and anchoring
makes cores more frequent than the control (lists shrink). Petersen: residual = Petersen graph with 3-lists, degree = list size —
coloured by the degree-choosability theorem (not a Gallai tree), geometry unnecessary. KKM cores: 6–20 vertices, mostly 3 colours.
Prediction half right: at T = 0.99 the cores are dominated by ≥ 4 colours (67 %); at the tight levels they are short-list (99 %), but
there same-list short edges occur with the contacts too (6,479 in 31 sets), so the branch "short-list cores with R2 structure" does
not apply either. DECISION EXECUTED: SEP-1c PARKED — not refuted (no counterexample on admissible sets), not worth a
separate bet (the remaining problem is the list-extension problem open3b pursues). REOPEN on a named mechanism: a lemma using
Σ λ_a p_a = 0 for edges between different type regions, or a degree bound in the ≥ 4-colour cores. Failure classification
(review 1613 CHANGE 2): the plain-SEP-1 gadgets are admissible-set refutations (exact); undecided CEGAR runs are solver limits.

## Open5 — review 1113 rule: SEPARATOR + BOUNDARY-LIST EXTENSION (full account o5/SEP.md; reviewers 13:05, 13:35, 13:55, 14:40: fixes applied)
SHORT ANSWER (16:05; superseded at 16:36 by review 1613: SEP-1c PARKED, see block above):
 1. Rule SEP-1c (separator = the five contacts, partitioned by proximity < 1/2; one anchored colour per cluster + free colours;
    list-colouring extension of G_T(K) − contacts; set-dependent, no fan) passes every admission test — CERTIFIED in exact arithmetic on
    all 95 exact blockers of R086/R091/R092 (T = 99/100 and 19/20) and on the Petersen set — and every adversary run (NUMERICAL: no
    counterexample at T = 0.88–0.99 over ~50 configurations).
 2. Near-lossless (NUMERICAL): SEP-1c value = unrestricted COL on the hardest known sets and on 29 of 30 sets built by low5's dcegar
    adversary at 19 configurations (+0.0016, i.e. 0.18 %, on the 30th); plain SEP-1 loses up to 0.13 where contacts nearly coincide —
    numerically Lemma SEP is as plausible as the finite-margin statement itself (hardest known sets ≈ 0.90).
 3. PROVED: S0–S4, W′, W2′, BIP₀, monotonicity in T, "K-dependent separator partition = unrestricted colouring"; W′, W2′, S0, BIP₀ also
    PROVED IN LEAN (lean/SepW.lean, lean/SepBIP.lean; any real inner product space; axioms propext, Classical.choice, Quot.sound).
    BARRIER (exact): plain SEP-1 (unpartitioned separator) fails — 17 certified gadgets, crux5 configuration up to T = 197/200, E6 at
    19/20; T = 99/100 open — so the partition is needed for margins ≥ 1.5 %.
 4. Proof target: LEMMA SEP — SEP-1c colours every finite admissible set of R5 (containing the five contacts) at T = 0.99; it gives the
    1/100 margin on R5 only (Open5Fin also needs the other five-contact pieces). Local structure is understood numerically (type region
    with |F| far contacts: lists of size 5 − |F| = expected chromatic number; BIP, conjectural beyond BIP₀, for 2-lists); open core:
    consistency ACROSS type regions. No computational certification route (S4: ε-nets ≈ 10⁸ points).
RULE SEP-1c: clusters = components of {contact distance < 1/2} (each must have no far pair); cluster → anchored colour, the 5 − #clusters
others free; x gets the free colours + the anchored colours of clusters with no contact at distance ≥ T. SEP-1 = five singleton clusters.
T = 0.99 fixed (0.97–0.88 are robustness levels; by monotonicity a colouring at T′ < T works at T).
CERTIFIED / PROVED (files under o5/, logs o5/logs/):
 - Admission: sep_cert.py (SAT colouring, every list and monochromatic pair checked in Fractions) 95/95 at 99/100 and 19/20;
   petersen_cert.py: explicit Petersen list assignment exact at 4 radii (r 0.30013–0.31752), both T.
 - Barrier: gadget.py + independent gadget_check.py (Fractions; contacts on the sphere, exact positive weights, affine rank 4, points
   strictly inside, all pairs ≤ 1, exhaustive list colouring): 17 gadgets — crux5 configuration up to T = 197/200 (odd 5–21-cycles,
   parity paths), E6 at 19/20; minimal float cores (sepmin.py) are such 2-list parity structures.
 - Lemmas (o5/SEP.md): S0 lists non-empty; S1 points with the same singleton list independent (under S1's inequality); S2 no near-diametral K₄ below
   r = 3T²/8; S3 minimal counterexamples (Gallai forest); S4 ε-net reduction with 2ε loss; W′/W2′ (a point / a far pair near-diametral
   to all of F needs Λ_F (T² − 2r) ≤ 2√r|q_F| / ≤ √(4r − T²)|q_F|); exact consequences at nearreg0333, fr031, al_h7 (wexact.py): every
   list has ≥ 3 colours, same-type 3-list points independent; BIP₀ (pairwise non-acute F: same-side points of Ω_F ≤ √(2r) apart).
NUMERICAL EVIDENCE:
 - Pool CEGAR (∃∀ SAT over all admissible subsets of 700–6000-point pools): plain SEP-1 survives 16 configurations at 0.99, 11/12 at
   0.97, 8/9 at 0.95 (failures only with contacts 0.044 / 0.093 apart); SEP-1c: no failure anywhere — 0.97 (rconf2 8/9 UNSAT, rc03
   undecided; δ-test 4/4; 6000-point pools at E1b, nearreg0333, adv036), 0.95 (24 configurations), 0.93 (5), 0.91 (4), 0.88 (10: al_h7,
   E4, E6, drq03705, fr031, rconf/rc00, E1b, nearreg0333, adv036, rconf2/rc03; E5, bulk0333, rh02 undecided).
 - Structured adversaries at T = 0.99: 2-list parity gadgets (paths, odd cycles; joint configuration + gadget optimisation) and 3-list
   odd wheels: not found (best slacks −0.0035 … −0.10; positive controls found at T ≤ 0.985 resp. 0.85).
 - Calibration: pool CEGAR finds known obstructions at gap 4.8 % (b0333 0.83) but not 1.2–1.4 % or crux5 even at 5.8 %; low5's dcegar
   (unanchored) at 1.4–3.3 %; anchored dcegar too weak. Heuristic reading only: pool silence at T suggests "threshold ≲ T + 0.05",
   configuration-dependent (crux5: > 5.8 %).
 - Near-lossless: see 2. (dcegar builds non-5-colourable admissible sets at T = 0.85 at 16 of 17 configurations tried (E4: stall) —
   so β₅ ≥ 0.85 there, float; at T = 0.88, 0.90 it stalls at E1b, E6, adv036, nearreg0333).
 - Falsified simplifications: SEP-2 (2 nearest contacts), greedy GN; radius-1 patch repair fails in 10/135 blocked insertions (radius 2
   repairs all), single Kempe swaps never.
EXPERIMENTS (each named before running; prediction → result → decision executed):
 - SEPDEV 13:10: few deviators from the Voronoi colouring, near walls → mixed (0 on large sets, 20–30 % on 15-point KKM sets) → superseded.
 - TYPE3 13:20: 3-far regions have no far pair when their contacts are ≥ 1/2 apart → held at 20/20 → W′/W2′ proved (exact at 3 configs).
 - GADGET99 13:30: plain-SEP-1 parity gadgets realisable at 0.99 → not found; certified up to 197/200 → record (plain SEP-1 refuted at
   margin 1.5 %, not at 1 %).
 - BREADTH97 13:42 (stop 3 h): SEP-1c survives 9 new random configurations at 0.97 → 8/9 UNSAT, rc03 undecided → evidence recorded.
 - HIGHR99 14:02: survives 6 near-regular high-r configurations at 0.99 → UNSAT in round 1 (whole pools coloured) → uninformative.
 - DELTA 14:10: δ = 1/2 insensitive (pairs 0.40/0.45 merged, 0.55 not) at 0.97 → no failure → δ kept.
 - CFGADV 14:15: 3-far far pairs impossible when contacts ≥ 1/2 apart → false (pair distance 1.0) → executed gadget branch: no SEP-1c
   gadget at 0.99 (parity paths/cycles); next target PARITY99.
 - BIP 14:45: same-side pairs in 3-far regions < 0.99 → held for δ-separated F (≤ 0.56; adversary max 0.543), fails only for
   near-coincident contacts → BIP recorded as structural conjecture; BIP₀ proved (also Lean).
 - WHEEL 14:45: no odd 3-list wheel at 0.99 → not found (−0.10; control at 0.85 found) → supports the dimension count.
 - LOWT 14:52 / LOWT2 15:25: failures at 0.88, cross-type → none (10 configurations UNSAT at 0.88, 4 at 0.91) → prediction failed;
   calibration needed.
 - CALIB 14:47 / DCEGAR 15:00: adversaries find known obstructions → pool at 4.8 % gap (not 1.2–1.4 %), unanchored dcegar at 1.4–3.3 %,
   anchored dcegar too weak → pool evidence labelled heuristic; switched to value comparisons (LOSSLESS).
 - LOSSLESS3 16:10: the same at 7 more configurations (E3, E4, E5, drq03705, al_h7, fr031, bulk0333; dcegar T = 0.85, then values).
   Prediction: SEP-1c − COL ≤ 0.5 % on every set. Decision: as LOSSLESS (a gap > 1 % ⇒ analyse and refine the rule). RESULT: equal on
   all 7 (UNSAT sets at 0.85 except E4: STALL set, COL 0.778); plain SEP-1 loses 0.013–0.13 at E3, E4, E5, drq03705. Prediction held.
 - LOSSLESS 15:52 / LOSSLESS2 16:02: SEP-1c − COL ≤ 0.5 % on dcegar's sets → equal on all 18 new sets (22/23 with the 5 earlier ones,
   12 configurations) → prediction held.
DECISION: SEP-1c is the Open5 candidate of the separator/list route; Lemma SEP is the proof target. Next proof steps: BIP for
δ-separated F (numerical margin 0.43), then the cross-type consistency lemma; a topological route (dimension count) is the candidate.

## Open5 experiments (prediction / stop / decision named BEFORE running; details o5/OPEN5.md, reviewed 09:35: fixes applied)
SHORT ANSWER (fan/landscape track, superseded by the separator/list track above at 11:29; methodological judgement, not a theorem):
single landscapes are parked in the bulk (E3; reopen on a landscape class surviving E3's adversary); finite fan atlases have room
(E2, E5): CANDIDATE RULE A8 = 8 fixed rotations of the Procrustes-aligned frame,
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
   cvc5 re-check). Stop: 13:00 UTC or z3 > 30 min per round. Decision: UNSAT => exact NOGO for the whole single-landscape class at that
   configuration (margin < 3 %); still SAT => E3 stays numerical. RESULT: killed 11:29 for review 1113 while still SAT (nearreg0333 53,
   fr031 54 witness sets; z3 rounds up to 738 s) => E3 stays numerical; PARKED (reopen: an exact method for the z3 learner at > 60 sets).
E5 TRANSFER — DONE: A8 (from E1b) <= .986 at 35 configurations (mean .967); the nearreg0333 atlas <= .996. Named decision: neither
   'uniform at .98' nor 'local at .99' => E7 (multi-configuration CEGAR, atlas_multi.py, 12 configurations, m 8 -> 14). E7 killed 11:29
   for review 1113 at max tau 0.98572 (worst E6) => neither branch decided; atlases PARKED (reopen: an exact method for atlas witnesses).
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
- Notes: o5/SEP.md (first section: review 1613 Lemma R + residual test ⇒ PARKED; rule SEP-1c, Lemma SEP, certified admission, barrier,
  Lemmas W′/W2′/BIP₀, S0–S4, evidence, experiment log), o5/OPEN5.md (Lemma KKM′, admission E1, atlases E2/E5, landscapes E3).
- Exact checkers and Lean: sep_cert.py, petersen_cert.py, gadget.py + gadget_check.py (gadgets/*.json, 17 certified), wexact.py;
  lean/SepW.lean (W′, W2′, S0), lean/SepBIP.lean (BIP₀); logs o5/logs/*.log.
- Residual test (review 1613): residual.py, residual_summary.py; results aws/o5resid/r0–r9.jsonl.
- Adversaries/structure: cfgadv.py, cfggadget.py, bipcheck.py, wcheck.py, sepmin.py, sepdc.py (anchored dcegar), sepval2.py,
  pairconf.py, lightconf.py + pconf/, lconf/, rconf2–rconf5/.
- Separator/list tools: sep.py (SEP-1/SEP-1c analysis), sepval.py (rule values vs COL), sep1_cegar.py (exists-forall pool CEGAR; env
  SC_MERGE, SC_KNEAR, SC_GENERIC), sepadv.py, sepgreedy.py, gn_adv.py, tmpl.py, patch.py, sepc.py, ftypes.py, sepstruct.py, typediam.py,
  petersen_adm.py, randconf.py + rconf/ (random bulk configurations).
- Fan/landscape tools (parked): blockers.py (95 exact blockers), adm.py, adm_summary.py, atlas_cegar.py, atlas_adv2.py, atlas_admit.py,
  atlas_transfer.py, atlas2opt.py, atlas_recheck.py, atlas_multi.py, a8_admit.py, kkmrule.py, e4_smt.py, e4_verify.py, e8_frames.py,
  ext/ (copies of open5's kkm_atlas.py (contact count generalised), kkm_block.py, geom5.py).
- Results: aws/o5adm, o5ac, o5tr, o5kr2, o5free, o5e4b, o5s1, o5s1b, o5s1c, o5s2, o5t95, o5sc, o5sc95, o5sc95b, o5big, o5rc,
  o5br97, o5hr99, o5delta, o5t93, o5lowt, o5lowt2, o5calib, o5calib2, o5dc, o5dc2, o5loss, o5loss2, o5loss3, o5loss4, o5resid (jsonl/out;
  *.npy sets are gitignored).
FILES
lean/: T4PRed.lean, T4PChk.lean, T4PAsm.lean, T4PFinal.lean, T4PC_07.example.lean.txt, gen_mods.py, lean_cert.py, aws_lean.sh, LEAN.md.
  Data (215 MB, not committed): AWS ~/l7lean/t4p/data, Borsuk/.scratch/t4lean/data; sha256 aws/lean/DATA_SHA256.txt.
Certificates/engine: t4pd.c, exact_check.py, exact_check2.py, cover_check.py, aws_exact.sh, band.py, BAND.md, ENGINE.md, aws/band0365.
Gaps: GAPS.md; tilecegar.py, mkcfg.py, cfg/short_q*.txt, cfgscan.py, richpd.py, t4fam.py, rulecegar.py, surgery.py, surgopt.py;
  aws/tcg, tcg2, cfg, cs3, cs4, rc.
Reviews: review/R1_band0365.md, R2_band0365.md, R3_lean365.md. Earlier map/tools: pdcf.py, cpd.py, cpdsearch.py, ruleopt*.py,
  hullcover.py, jointmult.py, tilemip.py, tilebar.py; aws/cs1, cs2, band03625b, tilemip.

SUGGESTED LINES (Open5, this scope; Open4 lines below are already banked in R092)
- TREE (Open5 bulk, separator/list route; PARKED at review 1613): "Rule SEP-1c (contacts as separator, clustered by proximity < 1/2,
  anchored colours, list extension of G_T − contacts). Admission CERTIFIED (95 exact blockers at T = 99/100, 19/20; Petersen). What the
  five contacts buy: only vertex-level restrictions (Lemma R: non-empty lists, short lists only at heavy contacts, same-list short
  vertices independent, BIP₀; PROVED, Lean); no contact-specific restriction on residual components on the 97 blocker sets (cores keep
  ≥ 4 colours / odd cycles as in a generic-separator control) ⇒ parked, not refuted; reopen on a cross-type-region or core-degree
  lemma using Σλp = 0 — agents/t4dep/o5/SEP.md".
- LEDGER tool (PROVED): "Lemmas W′/W2′: a point (pair) near-diametral to all contacts of F needs Λ_F (T² − 2r) ≤ 2√r |q_F|
  (≤ 2√(r − T²/4) |q_F|), q_F = Σ_F λ_b p_b; BIP₀: for pairwise non-acute F, same-side points of the 3-far type region are ≤ √(2r) apart
  (also PROVED IN LEAN: agents/t4dep/lean/SepW.lean, SepBIP.lean) — agents/t4dep/o5/SEP.md".
- NOGO (PROVED, exact): "plain SEP-1 (unpartitioned contact separator) fails at T = 197/200 at the crux5 configuration and at T = 19/20 at
  E6: 17 certified 10–26-point parity gadgets (gadget_check.py) — agents/t4dep/o5/gadgets/".
- LEDGER tool (PROVED, reviewed): "Lemma KKM′: a rule colouring x by argmax_k g_k(x) + β_k(K) (continuous contact-determined g, shift chosen
  per K, closed classes) fails on K iff one shift puts a far pair in each class: ≤ 10-point witnesses — agents/t4dep/o5/OPEN5.md".
- NOGO (NUMERICAL): "single shifted landscapes in the Open5 bulk (fans/power/curved diagrams with apex or weights per K): witnesses ≈ 1 against
  every tested landscape at fr031, nearreg0333, E1b; 2-frame fan atlases blocked at ≥ 0.993 — agents/t4dep/o5/OPEN5.md".
- NOGO (NUMERICAL): "list-colouring shortcuts of SEP-1: two nearest contacts per point (2-SAT) and greedy nearest-anchor colouring fail on
  explicit float sets — agents/t4dep/o5/SEP.md".
- TREE (NUMERICAL, record only): "finite fan atlas A8 (8 rotations of the aligned frame, apex per K): best blockers ≤ 0.986 at 35 R5
  configurations; no exact method for its 44m-dimensional witnesses — agents/t4dep/o5/OPEN5.md".
- METHOD note: "adversary calibration — pool CEGAR finds known obstructions ≈ 5 % below a certified floor (b0333: at 0.83, not 0.86);
  low5's dcegar ≈ 1.4–3.3 %; heuristic only: 'no counterexample at T' suggests 'threshold ≲ T + 0.05', configuration-dependent
  (crux5: > 5.8 %) — agents/t4dep/o5/SEP.md (experiment log CALIB, DCEGAR)".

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

