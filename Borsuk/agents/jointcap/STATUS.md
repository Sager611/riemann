WORKING
2026-12-04 13:06 UTC (date -u)
Agent jointcap — n = 4, all rows: coupled balanced + vertex–facet estimate for the union bound beyond r ≈ 0.31.

## Orchestrator review 2026-12-04_1212 adopted: ONE coupled inequality for balanced AND VF on the same K/adversary (DERIV §10).

## Claims (status)
- PROVED + reviewed (review_1.md: PASS ×4, PASS WITH FIXES ×1, fixes applied): Lemma J; θ-average identity ¼ − det A; Dm_K symmetric,
  spec ⊂ [−½,½]; Theorem L* (exact first-order event 𝓕 = ∪ lenses; realisable pointwise); K_★ (E₁ = 0 constant-width body).
- PROVED (same proof, pending review 2): Theorem L*_joint: E₁ ≤ (1/2π²)∫(15ψ_bal + 20ψ_vf)(φ_K, |m_K|) for every completion K, r < 0.3125;
  pointwise optimality (no first-order condition at d* can shrink 𝓕; Hermite check numerically = 1.000).
- NUMERICAL (ψ by SLSQP membership = lower estimate; B = layer-cake LP, ONE two-sided-ball tube budget):
  B_joint = 0.66 (0.308), 1.21 (0.3101), 2.19 (0.3121; VF fully absorbed, separate sum 2.23; Theorem V's decoupled VF budget 0.264).
  Adversaries (both families, forced directions): X_★ (E₁ = 0) 0.31 / 0.62; Σ-sets ≤ 0.25 / 0.39; Σ true E₁ 0.024 / 0.037.
- DECISION (brief): no admissible set saturates (decoupled: bound 17.9 vs ≤ 0.59 realised at r_vf; coupled: 2.19 vs ≤ 0.62 at 0.3121).
  Route NOT barred below 0.3121 by any set found, but the provable first-order coupled inequality stops at r₁ ≈ 0.3095 (tube capacity).
  Beyond needs (A) per-K local lemma Ψ* ≤ ψ/2.2 or (B) a global area inequality ×2.2 below the tube capacity (DERIV §11).

## Running
AWS job1 (started 13:05): per-K local capture for Σ/Lenz/hub fields at r_vf (Ψ* evidence), ψ at r = 0.316 (where X_★'s first-order
charge crosses 1 = exact barrier radius for union-of-lenses methods), cubic-harmonic adversary search at 0.3121. Local: ψ_bal at 0.311.

## Next
Fetch job1; review 2 (Theorem L*_joint, LP argument, decision logic); final write-up with NOGO/TREE lines.

## Files (Borsuk/agents/jointcap/)
DERIV.md (§1–11), review_req_1.md, review_1.md, jc.py, t1_check.py, consts.py, nevent.py, sigma_exact.py, sigma_true.py, fset.py, fset_vf.py,
fset_h.py, cmp_h.py, psi.py, psi_wide.py, psi_vf.py, bound_star.py, bound_joint.py, zonal.py, zonal_bb.py, adv_poly.py, adv_shapes.py,
adv_eval.py, adv_cubic.py, local_capture.py, local_capture2.py, aws_job1.sh (+ *.out, *.json, aws/)

