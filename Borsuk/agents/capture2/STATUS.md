DONE
2026-12-03 19:29 UTC (date -u)
Agent capture2 — n = 4, union bound beyond r_vf = (4 − √6)/5 ≈ 0.310102: two-family (balanced + vertex–facet) capture.
Write-up: CAPTURE2.md. Reviews: review_capture2_1/2/3.md — fresh reviewers, PASS WITH FIXES ×3. Every fix is applied; no certified
ceiling changed.

## Answer (orchestrator's distinguishing test, review 1913 START 3)
Vertex–facet chords do NOT prevent the bound. For r_vf < r ≤ 0.3121 the VF share of E₁ is small and certified. What fails is the
balanced family's decoupled step D4: the Lipschitz cap, which multiplies separate layer and cap estimates.
- D4's cap factor is trivial from r = 0.31 (proved).
- The VF budget leaves room through 0.3121.
- No inequality that survives the known barrier (i.e. a coupled balanced estimate) is in hand, so this agent stops as ordered.

## Claims (status)
1. CERTIFIED — Proposition C0, a near-converse of Proposition VF: no unbalanced unit chord in C₀ ∩ B̄(0,R) for r ≤ 0.3101
   (≈ r_vf − 2.0514·10⁻⁶).
   - So M1's Lemma-C sign step (Σσ = 0) holds to 0.3101. Before: certified to 0.3042, SLSQP beyond.
   - Certificate: `vf_capture.py empty 101 10000`, an interval B&B with 10,035 boxes, all refuted.
2. PROVED with certified constants — Lemma V and Theorem V. Unbalanced chords (σ = (+,−,−,−) up to symmetry) stay near 4 rigid VF
   chords per cell. Exact reduced identities (I1)–(I9) feed Theorem L's layer/tube argument.
   - Bound: E_vf ≤ 40 ε_v g(ρ_v/κ_v)/(g_v F(ρ₀)) ≤ 0.000320 / 0.006112 / 0.037148 / 0.264428 at r = 0.3102 / 0.3105 / 0.311 /
     0.3121.
   - Certificate: `vf_capture.py sup N 10000`; `DISPLAY` lines are exact rational checks.
   - Brief barrier option "VF capture admits no layer bound": false.
3. PROVED — Corollary R (sufficient condition): E₁ ≤ E_bal + E_vf.
   - UB(1) at r ≤ 0.3121 follows from sup_X E_bal < 1 − E_vf: 0.99968 / 0.99388 / 0.96285 / 0.73557.
   - δ² form: C ≤ 9,014 to r = 0.3105 and C ≤ 7,957 to 0.311 (observed balanced coefficients ≈ 250–365; Theorem L's proved
     54,300 holds only for δ ≤ 0.0042).
   - Scope: T = 1, compact X, contact-free. The E_T / explicit-margin extension is open (it must change D1 and the midpoint/gradient
     estimates as in LAYER.md §10).
4. PROVED — Proposition D4 (exact witness, from review 1): for r ≥ 0.31 a balanced unit chord has |m − m₀| + |u − d_σ|/2 > s₀.
   - Witness: s = (a+h, a−h, 0, 0), t = (0, 0, a+h, a−h), h = 1/10, a = √0.19.
   - Hence Theorem L's ρ₁ > s₀ and its cap factor is trivial from 0.31 on, before r_vf. Its layer estimate is not shown to fail.
5. COMPUTED / NUMERICAL (approximate; labels in CAPTURE2.md §4).
   - Theorem L's own formulas on its relaxed domain: ≈ 1.68 (0.305), 29 (0.308); cap ratio ≈ 1.18 and m_low < ε at 0.3101.
   - SLSQP candidates for true balanced chords at r_vf: D4 sum ≈ 1.009 s₀; hub-model cap ≈ 0.45 s₀.
   - SLSQP for VF chords: Ω, τ, ρ ceilings within ≈ 0.34 %; ε ceilings ×1.5–1.9 the candidates.
6. Not found: an admissible family with true E₁ ≥ 1 below 1/3 (largest observed ≈ 0.405 at 1/3). The union bound itself is not
   obstructed by known families.

## Files (Borsuk/agents/capture2/)
- CAPTURE2.md (statements, proofs, tables); review_capture2_1.md, review_capture2_2.md, review_capture2_3.md.
- vf_capture.py (+ iv.py, copy of agents/chords4/iv.py).
  - Runs: sup_102/105/110/121.out (`uv run --no-project --with mpmath python vf_capture.py sup N 10000`, 36–70 s each).
  - Runs: empty_0100.out, empty_0101.out (`… empty 101 10000`, 2 s).
- check_vf_identities.py (float check of I1–I9; numpy + scipy).
- vf_numeric.py (SLSQP, VF chords); bal_numeric.py and bal_numeric.out (SLSQP, balanced chords); thmL_probe.py and
  thmL_probe.out (Theorem L formulas on a relaxed grid).

## Suggested lines
- LEDGER / tools:
  - "Proposition C0 (certified): Lemma-C sign step (all unit chords of a cell balanced) holds for r ≤ 0.3101 (near-converse of VF)
    — agents/capture2/CAPTURE2.md."
  - "Theorem V + Corollary R: VF share of E₁ ≤ 0.006112 at r = 0.3105, ≤ 0.037148 at 0.311, ≤ 0.264428 at 0.3121; UB(1) on
    (r_vf, 0.3121] reduces to a balanced bound E_bal < 1 − E_vf (sufficient)."
- NOGO, replacing the R096 line's trigger:
  "Balanced-capture union bounds beyond r_vf — the VF family is NOT the obstruction (capture2: certified VF layer bound, E_vf ≤ 0.037
  at 0.311); Theorem L's D4 Lipschitz cap is vacuous from r = 0.31 (proved, exact witness). Method barrier for D4 only — other
  decoupled estimates are not excluded. Trigger: a balanced estimate avoiding D4 (K-dependent cap / joint (d*, m*) density) with
  E_bal ≤ 0.96285 at r = 0.311, or a balanced δ² law with C ≤ 7,957 on δ ≤ 0.011."
- TREE (P12/UB node): "Two-family capture done (capture2): VF is lower order on (r_vf, 0.3121]. UB beyond 0.3042 needs a balanced
  estimate that avoids D4 (cap factor trivial from 0.31). Route open, not funded by more families or sharper D4 constants."
