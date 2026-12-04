DONE
2026-12-04 16:05 UTC — agent jointcap, n = 4 (brief: coupled balanced estimate for the union bound beyond r ≈ 0.31; orchestrator review
2026-12-04_1212: balanced AND vertex–facet on the same adversary as one inequality). Details: DERIV.md §1–13; reviews review_1/2/3.md.

## Decision (brief)
- Decoupled (Theorem L: layer × Lipschitz cap): NO admissible set saturates it. Exact-chord bound 17.9 at r_vf vs ≤ 0.59 realised: Theorem L
  loses on its own estimates (clean negative).
- Coupled: the exact first-order joint event is Theorem L* (PROVED, pointwise sharp). Nothing saturates it near 0.31 (best E₁ = 0 sets:
  0.62–0.66 at 0.3121, NUMERICAL), but it cannot reach beyond ≈ 0.3136 (NUMERICAL) and is barred at 0.3145 (CERTIFIED, Theorem B★).
  So no coupled first-order inequality gives E₁ < 1 on any real range beyond 0.3121.

## Results (labels)
- PROVED: Theorem L*_joint (review_2 C1 PASS): E₁ ≤ (1/2π²)∫_{S³}[15ψ_bal + 20ψ_vf](φ_K, |m_K|) for ONE completion K, r < 0.3125.
- NUMERICAL: the one-budget LP gives 0.66 / 1.21 / 1.52 / 2.19 at r = 0.308 / 0.3101 / 0.311 / 0.3121, and the volume-coupled LP gives
  0.656 / 1.170 / – / 1.888. VF is absorbed (B_vf alone 0.037 at 0.3121, versus Theorem V's 0.264). Ceiling r₁ ≈ 0.3095. A certified
  outer approximation of 𝓕 would move the proved UB(1) from 0.3042 to ≈ 0.309 (parked: no named threshold crossed).
- CERTIFIED: Theorem B (review_2). X_c = B̄(c,½) ∩ B̄(0,R), |c| = 0.12, has E₁ = 0. Every single-direction region rule charges it:
  ≥ 1.084057 at r = 0.316 and ≥ 1.751750 at 0.317. The rules covered are Theorem L, L*, L*_joint, the Theorem V route and M1, with any
  tube/volume/LP input on top. X_c is not circumcentred.
- CERTIFIED: Theorem B★ (review_3, fixes applied). X_★ = K_★ ∩ B̄(0,R) has E₁ = 0, is circumcentred and has circumradius √r. Every
  region rule, even one valid only for circumcentred sets, charges it ≥ 1.016899 at r = 0.3145 and ≥ 1.239810 at 0.315. So the region-route
  ceiling satisfies r₁ ≤ r_𝓡 ≤ 0.3145. Pipeline: cert_box → cert_verify2 → cert_kstar.
- NUMERICAL: a per-K capture at r_vf is ≤ 0.21·ψ on local fields (route A evidence).

## Dead (proved scope) / parked
- DEAD for r ≥ 0.3145 (circumcentred) and r ≥ 0.316 (any X ⊂ B̄(0,R)): single-reference-direction region rules (summed universal region
  fractions), any global input. This complements NOGO's M1 Hopf-cap barrier (cap2, 1/3) for the layer family. NOT covered: per-body
  conditional capture Ψ* and correlated/multi-direction estimates.
- PARKED (A) per-K lemma Ψ* ≤ ψ/2.2. Reopen when there is a proof idea for one body's O(3)-capture fraction, for example the §5 area law
  (density ¼ − det A).
- PARKED (B) a global inequality ×2.2 below tube capacity. It is capped by r_𝓡 ≤ 0.3145; reopen only if r ≤ 0.3145 becomes a target.

## Files (Borsuk/agents/jointcap/)
- Notes and reviews: DERIV.md; review_req_1–3.md; review_1–3.md.
- Certificates: cert_barrier.py, cert_verify.py and cert_r31{6,7}.txt; cert_r31599999.txt; cert_box.py, cert_verify2.py and cert_kstar.py
  with cert_kstar_0.31{45,5}.txt and cert_verify2_0.3145.txt; plan_*.json; aws/cert/, aws/kstar/.
- Numerics: psi*.py, bound_*.py, adv_*.py, local_capture*.py, psi_slice.py, est_table.py.
- Not committed: _vendor/ (mpmath, gitignored).

- Size note: aws/kstar/ holds 35 MB of witness JSON (every file < 5 MB). Keep table_*.json and cert_*.txt; cbox_*.json can be regenerated with aws_job5.sh / aws_job6.sh (about 25 min each on the box).
