WORKING
2026-12-04 14:55 UTC
Agent jointcap — n = 4: coupled balanced + vertex–facet estimate for the union bound beyond r ≈ 0.31 (brief + review 2026-12-04_1212).

## Results so far (details DERIV.md §1–12; reviews review_1.md, review_2.md)
- PROVED (review_1, review_2 C1 PASS): Theorem L* (exact first-order event 𝓕, pointwise sharp); Theorem L*_joint: E₁ ≤ (1/2π²)∫(15ψ_bal + 20ψ_vf)
  on ONE completion K (r < 0.3125) — the orchestrator's single coupled inequality for balanced AND VF on the same adversary.
- NUMERICAL: one-budget LP for L*_joint: 0.66 / 1.21 / 2.19 at r = 0.308 / 0.3101 / 0.3121 (volume-coupled 0.656 / 1.170 / 1.888); VF absorbed;
  provable ceiling r₁ ≈ 0.3095. Adversaries with E₁ = 0: X_★ 0.62, best cubic 0.66 at 0.3121 → no set saturates near 0.31.
- CERTIFIED (review_2: C3, C4 PASS WITH FIXES, applied): Theorem B — X_c = B̄(c,½) ∩ B̄(0,R), |c| = 0.12, E₁ = 0, but every single-direction
  region rule (Theorem L, L*, L*_joint, V-route, M1, any LP on top) charges it ≥ 1.084057 at r = 0.316 (≥ 1.75175 at 0.317); strict: r_𝓡 < 0.316.
- NUMERICAL: region charge of X_★ crosses 1 at r ≈ 0.3136 (0.81 / 1.12 / 1.52 / 2.24 at 0.313 / 0.314 / 0.315 / 0.316).

## Running
AWS job5: X_★ certificate (circumcentred barrier, removes Theorem B's caveat that X_c is not circumcentred): witness search on 304/305
(φ,|m|) boxes at r = 0.315 then 0.3155 (cert_box.py → cert_verify2.py → cert_kstar.py). ~2 h each.

## Next
Verify + integrate X_★ certificate; DERIV §13; review 3 (X_★ certificate); final STATUS DONE.

