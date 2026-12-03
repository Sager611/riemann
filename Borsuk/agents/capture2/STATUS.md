WORKING
Thu Dec  3 19:15:41 UTC 2026 (date -u)
Agent capture2 — n = 4, union bound beyond r_vf = (4 − √6)/5 ≈ 0.3101: two-family (balanced + vertex–facet) capture.

## Current claim (write-up: CAPTURE2.md; fresh reviewer pending)
Distinguishing test answered: vertex–facet (VF) chords do NOT prevent the bound; the loss is the decoupled layer × Lipschitz-cap
product of the BALANCED family.
- CERTIFIED (Prop. C0): no unbalanced unit chord for r ≤ 0.3101 (Lemma-C sign step to r_vf − 2·10⁻⁶; was 0.3042 + SLSQP).
- PROVED + certified constants (Lemma V, Theorem V): VF chords stay near 4 rigid VF chords/cell; layer/tube bound gives
  E_vf ≤ 0.00032 / 0.0061 / 0.037 / 0.264 at r = 0.3102 / 0.3105 / 0.311 / 0.3121 (≈ 3–7·10⁴ (r − r_vf)²).
- PROVED (Cor. R): E₁ ≤ E_bal + E_vf ⇒ UB(1) on [r_vf, 0.3121] reduces to sup E_bal < 1 − E_vf (0.963 at 0.311; δ²-form C ≤ 7,957).
- Balanced obstruction: Theorem L > 1 from 0.3043 (certified); its cap/gradient steps vacuous by r_vf (computed); true chords:
  Lipschitz cap 1.009 s₀ at r_vf vs hub-attained 0.45 s₀ (NUMERICAL) = the lost correlation.
No inequality surviving the known barrier (coupled balanced density) in hand → per orchestrator review 1913: write answer, stop.

## Files
CAPTURE2.md; vf_capture.py (+iv.py), sup_102/105/110/121.out, empty_0100/0101.out; check_vf_identities.py; vf_numeric.py;
bal_numeric.py/.out; thmL_probe.py/.out.

## Next
Fresh reviewer on CAPTURE2.md (statements + proofs inline) → apply fixes → DONE by 21:45 UTC.
