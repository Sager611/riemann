DONE
2026-12-03 11:49 UTC (date -u). Node: Open4 (four contacts, open window 0.301 < r < 0.365; M1-T below, Lean T4Rule(365/1000) above).
Last assignment (review 1113): prove PCF — an unblocked rotation of the circumcentred regular-simplex fan for every admissible set —
or falsify it with an exact admissible set blocking every rotation. ANSWER: neither; PCF is OPEN on (0.302 + ε, 0.365). Full memo:
ROUTE.md §0 (two fresh reviewer rounds, fixes applied). No crux3 run changes this decision, so work stops here.
Reviewer verdicts behind the PROVED items: L14 CORRECT WITH MINOR FIXES (applied); L14′ used as P0 in ROUTE.md §8 ("P0 and the
closed-fan route are sound"); the memo's proved items (compactness extension of M1 past 0.302 — proposed by the reviewer —, PCF ⟺
finite rotation portfolio on a compact family, E₁ ≥ 1 for any blocking set) accepted in the second memo review once its fixes
(compact-family qualification, non-explicit ε) were applied. Resumed by the watchdog at
2026-12-03 11:49 UTC: no newer review than 1113; nothing running on AWS; status unchanged.

CLAIMS (status)
1. PCF, PROVED part: r ≤ 0.302 explicitly (ub's Theorem M1, contact-free) and on [0.302, 0.302 + ε) for a non-explicit ε > 0
   (M1 + lemmas.md L14 upper semicontinuity + compactness). Nothing explicit above 0.302.
2. PCF, falsification: NO blocking set. A blocking set needs E₁ ≥ 1 (PROVED necessary condition). NUMERICAL, exact unit pairs:
   all 53 exact project sets with 0.3 ≤ r ≤ 0.365 have sampled E₁ ≤ 0.699 and P_good ≥ 0.436 (20,000 fresh rotations each, pgood.py);
   adversaries aimed at P_good from the contacts alone (pcfadvT.py, 8 configurations) stop at search P_good ≥ 0.539; ub38's saturated polar
   stars 0.39–0.45 just above the window; fansat: no subset of the 2,828 / 5,828-point adversarial pools blocks 300 fans even at
   distance 0.94 / 0.92.
3. Why no proof (ROUTE.md §0.3): first-moment estimates lose ≈ 600–800× (M1.md Remark 3) against sampled room ×1.43; witness-based
   certification fails on R091's sets contacts ∪ S(0, 1 − √r) (their witness body is all of Ω, which no sampled rotation splits);
   footprint certification needs ≈ 10⁶ regions (estimate); PCF ⟺ a finite rotation portfolio on a compact family (PROVED), but
   certifying a large portfolio is an 8|F|-dimensional infeasibility problem. What would settle it: a global capacity inequality for
   unit-chord families of diameter-1 sets (ub's missing lemma) — e.g. E₁ < 1 or the second-order form P3 (ROUTE.md §8).
4. Reduction lemmas (PROVED, reviewed; lemmas.md): L14 — pointwise strict PCF on a Hausdorff-compact family ⇒ one uniform margin
   realised by fans; L14′ — τ (best 5-partition) is 2-Lipschitz, so any pointwise splitting of a compact family gives a uniform
   margin. They convert success into a margin; they do not supply success.
5. CERTIFIED (finite): crux4 band-0.97 point set (2,204 exact points; no fixed rule reaches 3.001 % on it): every admissible subset is
   split by one of 300 explicit rational fans into parts of diameter < 0.96 and < 0.95 (sepcert.py: kissat + drat-trim; independent
   sepcheck.py: regenerated CNF sha256 match + drat-trim VERIFIED, 08:19 and 11:47 UTC).
6. EXACT split certificates (splitcert.py, cert/splits/README.md): certified obstructions at r = 3/10 (9.01 %), 1/3 (7.95 %;
   near-degenerate 7.84 %), 73/200 (10.46 %); all strongest union-bound adversaries (12.86–23.77 %); low5's Open5 ceiling set
   (certified 9.723 %): a fan reaches 9.7216 % — the fan is optimal there to 1.4·10⁻⁵.
7. CERTIFIED ceilings (CEILINGS.md): Open4Fin false for η > 12.01 % (r₄ > 3/10; also at 73/200), > 9.06 % (r₄ > 1/3); fixed rules
   ≤ 2.108 % over Open4 (Θ1); crux4 fixed rules < 3.001 %; T_d-equivariant covers ≥ 1.009. Lean: lean/FiniteMargin.lean,
   lean/ContactWeight.lean (L12), standard axioms.
8. NUMERICAL, patch extension (ROUTE.md §7): RU = fan + move one bipartite side of each bad cell's far-pair graph to the runner-up
   cells; at distance 0.99 it succeeds on ≥ 0.82 of sampled rotations for every Open4 exact set (plain fan ≥ 0.32), also after three
   rounds of adversary search aimed at RU (best search values 0.847 Open4, 0.799 Open5); failure obeys a PROVED second-order inequality whose
   sampled value is ≤ 0.30 (E₂-adversary 0.28). Not a proof of anything universal.
9. NEGATIVE corrections: efree.py's X-free values below 1 (r = 0.31–0.32) were sampling artefacts — accurate maximisation
   (efree2.py) finds a full Petersen pair of Ω in some cell for every sampled rotation at r = 0.31; X-free star control fails at the
   top (starfree.py: 85 % of rotations at short-edge 0.365).

SUGGESTED TREE / NOGO / LEDGER LINES
- TREE (Open4): PCF (central fan, rotation per set) OPEN on (0.302, 0.365); proved for r ≤ 0.302 (+ non-explicit ε); no blocking set
  (exact sets: P_good ≥ 0.436, E₁ ≤ 0.699; a blocker needs E₁ ≥ 1); a proof needs a global capacity inequality. Parked; reopen on a
  candidate capacity inequality or a candidate blocking construction with E₁ ≥ 1.
- NOGO: witness-based certification of set-dependent fans on Open4 (R091's contacts ∪ S(0, 1 − √r): witness body = Ω, unsplit by
  every sampled rotation).
- NOGO: configuration-fixed (X-free) central fans on Open4 from r = 0.31 (sampled; efree2.py).
- LEDGER: crux4 separation CERTIFIED at 0.95 (finite); fans optimal to 1.4·10⁻⁵ on low5's Open5 ceiling set (exact split); RU patch
  extension numerically robust (≥ 0.82 of rotations at 0.99 on every Open4 exact set).

FILES: ROUTE.md (§0 answer to review 1113, §1–2 route, §3 evidence, §4 separation, §7 RU, §8 proof program), REG.md, CEILINGS.md,
SHAPES.md, m4_structure.md (§A–L + efree correction), lemmas.md (L0–L14′), lean/, cert/ (um_*, u3_*, k6, sym, splits/), ub_exact/;
scripts of this session: pgood.py, pcfadvT.py, pcfadv.py, efree2.py, starfree.py, fanrepair.py, fanrepair2.py, ruanat.py, ru2nd.py,
ruadv.py, ruadv2.py, ruopt.py, e2adv.py, admission.py, angbip.py, splitcert.py, sepcert.py, sepcheck.py, evalrule.py; AWS outputs in
aws/ (pcf_*, pcf1_*, ru_*, ru2_*, ru3_*, e2_*, sw_*, splits*/, sep_band_09[56].*, sepcheck_095.txt). Nothing is running on AWS.
