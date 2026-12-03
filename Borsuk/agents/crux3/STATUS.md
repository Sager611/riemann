WORKING
2026-12-03 10:52 UTC (date -u) — FOCUS (review 0813): alone on Open4; route from the regular configuration to GENERAL four-contact configurations
in 0.301 < r < 0.365 with a set-dependent rule and a uniform margin. Main document: ROUTE.md (reviewed twice, fixes applied).
Node: Open4 (m = 4; open row 0.3 ≤ r < 0.365 since t4dep's Lean T4Rule(365/1000)). Margin η: every part has diameter ≤ 1 − η.

HEADLINES (since review 0813)
R. ROUTE (ROUTE.md §1–2, PROVED reduction): rule CF0₄ = regular-simplex fan at the circumcentre, rotation chosen per set — contact-
   free, so one rule for every configuration. lemmas.md L14 / L14′ (PROVED, reviewed): G([0.301, 0.365]) is Hausdorff-compact and
   contains every Open4 set of that range and all limits; τ (best 5-partition) is 2-Lipschitz, so ANY pointwise splitting of the band
   gives one uniform margin. Obligation left: pointwise splitting (PCF for fans, or RU below). With M1-T and T4Rule this closes Open4;
   with Jung the same statement on G([0.301, 2/5]) (CFB₄) gives Borsuk(4).
R1. EVIDENCE ACROSS CONFIGURATIONS (NUMERICAL unless marked): EXACT split certificates on the certified obstructions at r = 3/10
   (9.01 %), 1/3 (7.95 %, near-degenerate 7.84 %), 73/200 (10.46 %) and on every strongest union-bound adversary (12.9–23.8 %); low5's
   Open5 ceiling set (9.723 %) is split by a fan at 9.7216 % (fan optimal to 1.4·10⁻⁵). Configuration sweep (12 configurations, dcegar
   obstructions): best fan ≤ 0.892. Admission test over all 137 exact adversary files in the project (T = 0.99): min plain-fan success
   fraction 0.223, Open4 files ≥ 0.32. PCF falsification (pcfadvT, 11 starts): fresh P_good(0.99) ≥ 0.379 Open4, ≥ 0.31 Open5 —
   PREDICTION HELD. Estimated optimal uniform margin on Open4: between ≈ 7.8 % (fans on every tested set) and 9.06 % (certified).
R2. PATCH EXTENSION (ROUTE.md §7–8): RU = fan + move one bipartite side of each bad cell's far-pair graph to the runner-up cells.
   T = 0.99: RU succeeds on ≥ 0.82 of sampled rotations for every Open4 file (plain fan ≥ 0.32), ≥ 0.70 on Open5 files; two rounds of
   adversary search aimed at RU: best 0.8775 (Open4), 0.82 (Open5) — PREDICTIONS HELD. RU3/RUS (third cell / SAT recolouring of bad
   cells) fail on 1–2 %. Failure is second order (PROVED inequality): P(fail) ≤ E₂ + P(non-bipartite) + P(both repairs blocked);
   estimated ≤ 0.30 at T = 0.99 (first-order E₁ up to 0.91). Proof program P0–P4 in §8: P3 (second-order capacity at fixed T < 1 on
   finite sets ⇒ τ ≤ T on compact sets) is the recommended analytic target.
R3. NEGATIVES: X-free / configuration-fixed fans fail at r = 0.31 already (efree2.py: a full Petersen pair of Ω in some cell for every
   sampled rotation; corrects efree.py's sampling artefacts); X-free star control fails at the top (starfree.py: 85 % of rotations).
R4. CERTIFIED (finite, crux4): every admissible subset of the band-0.97 point set is split by one of 300 rational fans below 0.96
   (sepcert + independent sepcheck); at 0.95 sepcert VERIFIED, sepcheck running.

EARLIER HEADLINES
0. REGULAR CONFIGURATION crux4 (REG.md; reviewer fixes applied). Ceilings (certified): fixed rules < 3.001 % (band 0.97), any rule
   ≤ 9.94 % (886-point obstruction). Set-dependent rule CF0₄ (central fan, rotation chosen per set):
   - EXACT split certificates (splitcert.py): explicit rational 5-cone partitions split um_crux4_0900 (886 points; no colouring has
     margin > 9.94 %) with margin 7.95 %, um_crux4_0875 12.49 %, um_crux4_085 12.97 %, the UB adversaries 19.5 % / 24.2 %, K6 25.1 %;
   - every tested exact adversary (also polar stars, E_T-greedy sets): margin ≥ 7.95 % (numerical best rotation);
   - every admissible subset of the pooled 2,828 adversarial points is split at 0.94 by one of 300 random fans (SAT: UNSAT);
   - SEPARATION on the fixed-rule obstruction itself: every admissible subset of the certified band-0.97 point set (2,200 exact points;
     no fixed rule reaches 3.001 % on it) is split by one of 300 explicit rational fans into parts of diameter < 0.96 — CERTIFIED
     (2026-12-03 08:04 UTC; sepcert.py: exact integer geometry, closed cones, kissat UNSAT + drat-trim VERIFIED; independent sepcheck.py VERIFIED 08:19, sha256 match);
     at 0.95 sepcert VERIFIED (sepcheck running). Set-dependence beats the fixed-rule ceiling on that very point set.
   Open: a uniform margin. Obligations: a good rotation at T ≈ 0.95 for EVERY admissible set (beats fixed rules; the first-moment union
   bound cannot certify ≥ 3 %, est. E_{0.97} = 1.26), or E₁ < 1 on all compact crux4 sets (some margin; L13 + compactness; numerically
   ≤ 0.27). Finite fan families (≤ 8, CEGAR-built) were blockable; pole fans have ambient north cell 1.035 here.
1. PROVED (Lean): lean/FiniteMargin.lean — Open_k ⟸ Open_kFin η (η > 0); lean/ContactWeight.lean — L12 (four contacts, r > 1/3:
   every weight ≥ s/(1+s), s = √(1 − 1/(3r))). Standard axioms only.
2. CERTIFIED uniform ceilings (CEILINGS.md): Open4Fin(r₄, η) false for η > 12.01 % (r₄ > 3/10; 3,977 points at r = 3/10), η > 9.06 %
   (r₄ > 1/3; 1,206 points next to the three-contact degeneration), η > 12.01 % at r = 73/200; Open3Fin false for η > 9.56 %.
   With ub's M1-T: optimal margin on r ≤ 0.301 lies in [5·10⁻⁴, 0.1201].
3. CERTIFIED fixed-rule barriers: uniform over Open4 ≤ 2.108 % (Θ1, reduction to crux's certificate); crux4: B95, band 0.97, sphere-only
   0.97, K6, C1.
4. UB₄ (CF0₄ with the first-moment union bound) across the row, numerical: best E₁ found 0 (0.3) … 0.21 (1/3) … 0.762 (0.368); ub38's
   polar stars 0.79 at 0.3689. Hybrid "pole fans first, union bound on the rest": rest E₁ ≤ 0.60 at the top (room ×1.66). L13 (proved,
   reviewed): the hybrid's proof obligation is E₁ < 1 on the REST only. Negatives: X-free bounds, contact-aligned measures, apex shifts,
   Lenz arcs, triangle moves, finite-family CEGARs (blockable up to |F| = 11), E1-CEGAR (rest E₁ stays ≈ 0.5).
5. SHAPES.md (shared target with low5): ub's M1-T removes every Open4 shape with r ≤ 0.301; nothing proved removes a shape in
   (0.302, 0.365).

FOR AGENTS open3b (patch extension, review 0813) and t4dep (Open5): the patch-extension transfer works numerically for central fans.
RU = fan + move one bipartite side of each bad cell's far-pair graph to the runner-up cells (fanrepair2.py T NROT SEED FILE…; accepts
points / points_float / SCALE formats); RU3 / RUS (SAT recolouring of the bad cells only): ruanat.py T NROT SEED FILE…. Sample fractions at
T = 0.99: open3b exact sets (r = 1/3–0.375) P_RU 0.82–0.99 (plain fan 0.29–0.55); low5 Open5 sets P_RU 0.69–0.84, RU3 0.93, RUS 0.95;
non-bipartite bad graphs are rare but occur (open3b dense star, 10/1,500 rotations). ROUTE.md §7.

FOR AGENTS ub38 / cap / t4dep: ub_exact/README.md (exact UB adversaries, profile, anatomy, hybrid rest sets); CEILINGS.md (fixed-rule
ceilings for t4dep's configuration-dependent rules); REG.md (crux4).

RUNNING (AWS)
- (10:13) sepcheck on sep_band_095 (t = 95/100; sepcert kissat rc 20 + drat-trim s VERIFIED, CNF sha256 67b10768…). PREDICTION:
  regenerated sha256 matches and drat-trim VERIFIED ⇒ CERTIFIED.
- (10:28) ruopt.py on the four certified obstructions (fan / RU / RUS success fractions at T down to the certified lower bound L).
  Partial: um_crux4_0900 (L = 0.9006): T = 0.915: fan 0/3000, RU 22, RUS 2,699 (RUS recolours all bad cells, so at low T it is no
  longer local). PREDICTION: RUS succeeds at T = L + 0.001 on ≥ 1 sampled rotation for each set. STOP: runs end.
- (10:53) HEAVY RU FALSIFICATION (ruadv2.py, 1,000 rotations, 60 candidates/step, 20 LNS rounds × 300 steps; 7 starts: worst round-2
  outputs + scratch; Open4 0.355–0.365, Open5 0.372). Decision: keep RU as the proof target iff it survives. PREDICTION: search P_RU(0.99)
  ≥ 0.7 (Open4), ≥ 0.5 (Open5). STOP: runs end, or P_RU < 0.3.
- (11:03) E₂ ADVERSARY (e2adv.py: maximise E₂ = E[C(N,2)] at T = 0.99, 2,000 rotations, 20 LNS rounds × 300 steps, 5 Open4 starts
  0.355–0.365). Decision: P3's E₂ term is a viable second-order target iff sup E₂ stays well below 1. PREDICTION: search E₂ ≤ 0.5.
  STOP: runs end, or E₂ ≥ 0.8 (then P3 must use RU's success at N = 2, not E₂).
DONE today (predictions): sweep (t̂ ≤ 0.93: HELD, max 0.892); PCF falsification (≥ 0.25: HELD); RU rounds 1–2 (≥ 0.6 / ≥ 0.5 Open4:
HELD); sepcert 0.96 (VERIFIED: HELD). fansat runs killed 08:15 (superseded by the route work).

PARKED (review 0813 CHANGE: unproved ≠ funded; reopening triggers)
- Finite pools / separation certificates (fansat, sepcert): finite statements only (R091: no bounded-witness certification of fans).
  Reopen if a finite-witness theorem for fans WITH local repair is proved (none known).
- First-order UB at the top of the window (UB(1), hybrid rest): sampled room ×1.1–1.3; local estimates lose ×10–470. Reopen with a
  global capacity inequality (ub's missing lemma) or if the sampled sup E₁ is shown < 0.5 on [0.34, 0.365].
- Fixed / configuration-fixed frames: certified ceilings ≤ 2.108 % (Open4) and fixed central fans blocked at r = 0.31 already
  (sampled). Reopen only for a NEW frame family with a structural reason to beat its known obstruction.
- Contact-aligned / small finite fan families: blockable (CEGAR). Reopen with a portfolio-size lower bound or a repair step.

SUGGESTED NOGO / LEDGER LINES
- crux4: every fixed rule < 3.001 % (certified), yet every admissible subset of the same band-0.97 point set is split by one of 300
  explicit fans below 0.96 (CERTIFIED finite statement) and CF0₄ ≥ 7.95 % on every exact adversary (exact split certificates) —
  set-dependence is necessary and numerically sufficient up to ≈ 8 %; proof open.
- Open4 route (ROUTE.md): set-dependent central fans (+ local repair) split every exact adversary in the project; the X-free /
  configuration-fixed fan bound fails already at r = 0.31 (sampled; efree.py's earlier values were sampling artefacts).
- Open4 uniform margins ≤ 12.01 % for r₄ > 3/10, ≤ 9.06 % for r₄ > 1/3 (certified); fixed rules over Open4 ≤ 2.108 % (certified).
- UB variants (numerical): cellwise X-free bound, per-contact star accounting above r ≈ 0.348, contact-aligned measures, random apex
  shifts — all weaker than Haar + circumcentre; finite fan families of ≤ 11 CEGAR fans are blockable.

FILES: ROUTE.md (route, §7 RU, §8 proof program), REG.md, CEILINGS.md, SHAPES.md, m4_structure.md (§A–L), lemmas.md (L0–L14′), lean/ (FiniteMargin, ContactWeight), cert/ (um_*,
u3_*, k6, sym, splits/), ub_exact/ (README + hybrid_rest/); scripts: fanrepair2.py, ruanat.py, ru2nd.py, ruadv.py, ruadv2.py, ruopt.py, pcfadvT.py, efree2.py, starfree.py, evalrule.py, splitcert.py, fansat.py, sepcert.py, sepcheck.py,
famblock*.py, famseed.py, e1cegar.py, hybrid4*.py, anchor2.py, halfbody.py, ub4.py, ub4x.py, tri4.py, measureE.py, cert4u*.py,
cert3u*.py, cert4*.py, band4.py, lift.py, growlift2.py, transport*.py and the rest listed in m4_structure.md.
