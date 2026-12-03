DONE
2026-12-03 21:05 UTC (date -u) — agent crit5 (n = 4, Open5 bulk: reducible configurations in minimal far-pair graphs). Details: NOTE.md.
Reproduce: bash Borsuk/agents/crit5/run_all.sh (exact; output VERIFY_LOG.md, ends "ALL CHECKS PASSED"; ~2.5 min).

## Answer to the brief: NEGATIVE (exact admissible sets without the reducible configurations)
Five-contact geometry does not force a reducible configuration. R1 = far-degree <= 4, R2 = nested N(u) ⊆ N(v), R3 = non-Gallai
induced component of degree-5 vertices, R4 = vertex whose every 5-colouring of G - v extends, R5 = one colour pair {a,b} whose
components (any number) can be swapped to free a colour (Kempe). Reducibility lemma = every nonempty induced subset of every
admissible set has one of them (this gives Open5Fin by induction).
1. Theorem NR — PROVED (reviewers r1-r5): at the residual configuration c* (r = 17/50, fixed rational contacts) for every T in (0,1)
   and k there are exact admissible X ⊇ Y (Open5Fin domain, no ContactRep 3/4) with G_T(Y) of min degree >= k and no nested pair
   (rational antipodal grid on a radius-1/2 circle lying ON the circumsphere + two hubs). => R1-R3 never unavoidable, at any T.
   Brief's examples: (i) near-contact nesting false; (ii) a vertex of degree <= 4 false (whole sets at T = 0.95/0.99/0.999: min deg 8).
2. Lemma C — PROVED (r3): contracting an induced subset toward o transfers any obstruction from T0 to every T < T0 (same contacts,
   ball, no new contacts); dilation by s <= 1/diam (diam < 1) extends a witness slightly upward.
3. Theorem K — CERTIFIED + Lemma C: R1-R5 are not unavoidable at every 0 < T <= 992008/10^6. Witness: low5's b0333_610 (exact,
   R^2 = 5592405/2^24) has lock-everything induced subsets at T = 0.99 (275 points) and 0.992 (225 points): every vertex v has a proper
   5-colouring of G - v with all five colours on N(v) and all ten colour pairs Kempe-locked; checked without any solver (klock_check.py)
   plus domain and R1-R3 (verify.py --sub), exact validity intervals (tinterval.py), dilation s = 1000002/10^6 (dilate_check.py).
   Further certificates on crux5_r333 at T = 0.905, 0.91, 0.92, 0.93, 0.94, 0.96, 0.97 (31-40 points).
4. R4 obstruction at every 0 < T <= 999/1000 — CERTIFIED + Lemma C (circle instances: every vertex has a blocking 5-colouring).
5. Search history (not claims about other subsets): the circle starting graphs at T = 0.95, 0.99 are emptied by recorded R1-R5 orders
   (4 Kempe steps, DRAT VERIFIED) — only those two starting graphs and orders; crux5 cores emptied at 0.945/0.95/0.975 (CaDiCaL-trusted).
6. Lemma RD — PROVED (r1): radial domination (x on segment o-v => N(x) ⊆ N(v)); never applies on the circumsphere.
7. OPEN: how far the R1-R5 obstruction extends; 0.992008 is a certified lower bound, not the endpoint (the dilated subset keeps its
   graph for s*sqrt(L) <= T < s*sqrt(H) ~ 0.99200815; Lemma C covers smaller T). b0333's R1-R3 core: 120 points at 0.993, empty at the tested thresholds 0.995/0.997/0.999. AWS bounded searches at 0.993 and 0.994 ended
   without a certificate (search failure, no claim; aws/klock_b0333_993.out, aws/klock_b0333_994.out).
Predictions: P1 (exact circle set at T = 0.99 with min far-degree >= 8, no nesting, no ContactRep 3/4) confirmed on attempt 1; P2 (b0333 at T = 0.99 has a lock-everything subset)
confirmed. Decision: node PARKED (critical-graph reductions R1-R5 dead for T <= 0.992008). Reopen trigger: a reduction beyond one
colour pair (Kempe sequences, multi-vertex reducible sets) with a geometric reason to be unavoidable, or a proof that lock-everything
admissible subsets cannot exist for T close to 1. Compact bridge: not applicable (barriers for a finite-set method).

## Reviews (fresh reviewer each round, verdicts recorded before claiming)
r1 20:01 GAPS (resonant M; 3 contacts fixed; R3 induced; scope; Kempe labels) fixed. r2 20:40 GAPS (contributed Lemma C; R5 definition;
certificates vs history; run_all) fixed. r3 20:48 GAPS (interval endpoint; DRAT parsing; empty-peel scope; 4-colourability) fixed.
r4 20:55 GAPS (dilation endpoint; diam<1 wording; T-equality check) fixed. r5 20:59 GAPS: confirmed the dilation and the obstruction
through T = 0.992008 inclusive; one unsupported clause ("far graphs of known adversaries nearly empty") deleted, wording fixed.
r6 21:01 GAPS: confirmed NR, Lemma C, Theorem K (through 0.992008 inclusive), RD, R4; one scope item ("empty from 0.995" ->
"empty at the tested thresholds") + wording + VERIFY_LOG refresh, fixed. r7 21:05 NO GAPS (final; checked the r6 items and Answer 6 / §7).

## Suggested lines (orchestrator)
- NOGO (proved): "Reducibility lemmas for Open5Fin from low-degree / nested / Gallai configurations (R1-R3) are false at every T < 1:
  exact circle-on-circumsphere sets at r = 17/50 with far-degree >= k and no nesting (Theorem NR) — agents/crit5/NOTE.md".
- NOGO (certified): "Critical-graph reductions incl. one-colour-pair Kempe swaps (R1-R5) are not unavoidable for any T <= 0.992008:
  lock-everything induced subsets of low5's b0333_610 (T = 0.99, 0.992) + contraction Lemma C — agents/crit5 (Theorem K)".
- TREE tool: "Lemma C: any obstruction to a finite-set (induced-subset) proof method transfers to all smaller T; dilation extends
  witnesses of diameter < 1 slightly upward — agents/crit5/NOTE.md §6".
- TREE tool: "kpeel.py (exact Kempe/R5 SAT test, DRAT via --dump), klock_search.py (bounded lock search), klock_check.py (solver-free
  lock certificates) — agents/crit5".
- LEDGER, Open5 row "0.301 < r < r_B": add "critical-graph reductions R1-R5 dead for T <= 0.992 (crit5, Theorem K)".

## Files (Borsuk/agents/crit5/)
NOTE.md (statements, proofs, tables), VERIFY_LOG.md, run_all.sh; build.py, build2.py, build_s2.py; verify.py, general_check.py,
dilate_check.py, tinterval.py, klock_check.py, ksat_check.py; kpeel.py, kempe_sat.py, klock_search.py, colour.py, cores.py,
convert_core.py, kempe_core.py (superseded); certs/ (sets, colourings, lock certificates), drat/ (*.dt/*.kissat transcripts; .cnf/.drat
gitignored), aws/ (AWS outputs), logs/, tests/.
