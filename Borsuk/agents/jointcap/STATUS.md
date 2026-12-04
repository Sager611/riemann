WORKING
2026-12-04 12:25 UTC (date -u)
Agent jointcap — n = 4, all rows: coupled balanced (+ VF) estimate for the union bound beyond r ≈ 0.31.

## Orchestrator review 2026-12-04_1212 (received 12:21): "bound balanced AND vertex–facet events on the same adversary, as one coupled
inequality, not separately." Adopted: (i) one integral over the SAME completion K with integrand 15ψ_bal + 20ψ_vf, one shared tube/area
budget in the layer-cake LP (not E_bal-bound + E_vf-bound); (ii) every adversary is charged for both families at once, and its true E₁
counts all sign patterns (sigma_true.py). Running: ψ_vf grids (psi_vf.py, F_vf = union of VF lenses about d_v).

## Proved so far (DERIV.md §1–6, §8; fresh review_1.md: Claims 1,2,3,5 PASS, Claim 4 PASS WITH FIXES — balanced σ, degenerate orbit; applied)
- Lemma J (exact capture identity, any sign vector); frame/mirror form; Dm_K symmetric, spec ⊂ [−½,½]; θ-average identity ¼ − det A.
- Theorem L*: P(cell holds a σ-chord) ≤ (1/2π²)∫ψ_r(φ_K(d), |m_K(d)|)dd, ψ_r = 2-sphere fraction of 𝓕(r) = ∪ lenses of captured chords
  (4 cross-distance constraints of K's d*-chord); every point of 𝓕 is realised by some admissible configuration.
- K_★ = {h = ½ + (Re z₁³ + Re z₂³)/16}: constant width 1, |m_K| ≤ 3/16 < √(1/20) ⇒ E₁(K_★ ∩ B̄(0,R)) = 0 for every r.

## Numbers (NUMERICAL)
| r | Thm L exact consts | Thm L* + tube (bal) | K_★ charge (E₁=0) | Σ charge (max) | Σ true E (κ=1) |
|---|---|---|---|---|---|
| 0.3101 | 17.9 | 1.21 | 0.31 | 0.25 | 0.024 |
| 0.3121 | 39.3 | 2.20 | 0.62 | 0.39 | 0.037 |
Per-K vs union: Σ(κ=0.6) per-d* capture 0.015 ± 0.005 vs ψ ≈ 0.135 (×9) (local_capture.py).

## Next
ψ_vf at 0.3121, 0.311 → joint LP (balanced+VF, one budget) and joint adversary charges; ψ_bal at 0.308 → first-order ceiling r₁;
then decision write-up (DERIV §9 updated) and second review.

## Files: DERIV.md, review_req_1.md, review_1.md, jc.py, t1_check.py, consts.py, nevent.py, sigma_exact.py, sigma_true.py, fset.py, fset_vf.py,
psi.py, psi_wide.py, psi_vf.py, bound_star.py, zonal.py, zonal_bb.py, adv_poly.py, adv_shapes.py, adv_eval.py, adv_cubic.py, local_capture.py (+ *.out, *.json)

