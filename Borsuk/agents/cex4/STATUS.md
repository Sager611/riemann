WORKING
2026-12-02 19:27 UTC
Role (review 1617, START 1): independent falsifier of open3b's full-row attempt (UB(1) on Open3 via central simplex fans). Question: can compatible far pairs block EVERY rotation (continuum O(4))? Current claim: NO sign of it — the blocked measure saturates far below 1 (P-ROT holds); SNAP thresholds are crossed by the certified T* ≥ 0.902793 (ledger).

RESULTS — open3b phase (2026-12-02)
- CERTIFIED (exact, DRAT, independent re-check tstar_check.py): T* ≥ 0.902793 at r = 1/3 (46-point admissible crux set; sets/tstar_r333.npy, out/tstar_r333_cert.json); also 0.897478 (39 points) and 0.87208 (15 points). T* record work STOPPED (review 1218).
- CERTIFIED independent check of open3's Lemma X counterexample (x_check.py): admissible, 867 unit pairs, TRI2 blocked under every quarter-boundary convention.
- NUMERICAL, continuum blocking (falsifier; Haar-corrected 17:55): rot_block.py (exact SLSQP placements blocking sampled good rotations) gets STUCK with fresh P(good) 0.914 / 0.903 (from contacts, T = 1 − 10⁻⁶), 0.797 (from the contact star), 0.929 (tstar_r333), 0.850 (T = 0.999); stuck_check.py: 24–28 of 30 good rotations cannot be blocked by any admissible point or pair. E_T (ub_eval.py, T = 0.999): ≤ 0.253 on completions, T* sets, C15*, Lemma X set (0.031); greedy E-maximisers ≤ 0.17. COMPACT contact star (star_exact.py, exact per-rotation tests, 40,000 Haar fans): E_1 = 0.405 ± 0.003 = 0.2027 + 0.2025 — the largest known; UB(1) has a factor 2.47 there. Report: falsifier_fans.md.
- NUMERICAL (exact family, 2026-12-02 19:27 UTC): X_0(r) = {p, q, r} ∪ S_p(r) ∪ ∂Cap(−p̂, θ_r/2) is admissible on the whole row and has E_1 = q*(θ_r) + s*(θ_r) = 0 / 0.028 / 0.140 / 0.333 / 0.400 at r = 0.30 / 0.31 / 0.32 / 0.33 / 1/3 (star_family.py) — the best known row profile; posted for agent ub in ub_adversaries.md.
- BUG FIXED (17:55): my rotation sampler lacked the QR sign fix (not Haar); all measure numbers re-run; verdicts unchanged.
- NUMERICAL, fans: best general AND central fan = t(X) on every hard set (≤ 0.9036); fan_cegar.py (10 × 400 points) never raised it; open3b's 0.915/0.922 fan values were defender artefacts (≤ 0.868).
- NUMERICAL, finite families (Lemma FF): random central families blocked (verified) for M ≤ 16 at T = 0.99 and M ≤ 12 at T = 0.999 (block_csp.py); the 36-family (out/cf0_family36_s11_U.npy) resists the CSP adversary at T = 0.999 ('UNSAT among candidates'); minimal-core extraction (ff_core.py) running.
- WARNING (found 15:20): V5 = SVD(I − J/5) is machine dependent (macOS ≠ AWS); families must be stored as 5×4 direction matrices; all cex4 scripts now use a closed-form simplex.
- PROVED (elementary, adopted in open3b/UB.md): shell bound — a same-cell pair at distance ≥ T has both radii ≥ √(T² − 5R²/9) − 2R/3 (0.5178 at T = 1). Rim lemma (posted 16:34): at a relative-interior point of K ∩ S(0, R) the normal cone is {x̂}, so capturable diametral pairs come only from the rim of the spherical part and from corners.

PREDICTIONS (written before the runs) → outcome
- P-SYM (written 2026-12-02 18:27 UTC, before the AWS runs): the CONTINUUM Π-rotation family of open3b's symmetric fans (α = 0, β ∈ S¹) is NOT blocked by my discrete adversary pirot_csp.py (grid CEGAR over β, sampled bad pairs per cell, SAT with lazy compatibility): coverage stalls at ≤ 90 % of the β-circle (open3b: 75–77 %; three Π-pole stars at 120° cap it). Falsifier: a set covering a 72,000-point β grid → exact rational set + interval cover of the circle (a 1-dimensional certificate) → Lemma SYM dead. Trigger: 2 runs (T = 0.999, 0.99999), 30 rounds or 3 h measured.
- P-T* [0.86, 0.91], below 0.91647: HOLDS (0.9036). P-T*(r) ±0.01 along the row: partly FALSIFIED (r = 0.30 is 0.02–0.03 lower).
- P-CF (no fan barrier at 0.95): HOLDS. P-ROT (no full block; P(good) ≥ 0.5): HOLDS.
- P-FF (CEGAR family size 40–400 at T = 0.99): running (ffU099_f36 first round > 2 h). P-LB (Lemma B at 0.99 survives the band CEGAR to 20,000 points): running, 12,400 points, no UNSAT.

EARLIER RESULTS (kept): barriers B1–B7, Theorem E, Corollary E1 (PROVED, reviewed; barriers.md, thmE.md); band barrier ε = 0.05 for Lemma B (CERTIFIED, 391 points; aws/bandcert_095.json); R5 β₅ ≥ 0.96999 (CERTIFIED); details in t3_crux.md, pair_r5.md, profile.md.

FILES (cex4/): crux_beta.py, cert_tstar.py, tstar_check.py, tstar_struct.py (T*); x_check.py, hexblock_exact.py (Lemma X); fan_eval.py, fan_struct.py, fan_cegar.py, cf0_master.py (fans); block_cegar.py, block_csp.py, ff_cegar.py, ff_core.py, block_check.py, block_check_machine.py, fam_vs_body.py, fam_to_U_aws.py, v5_probe.py (FF); ub_eval.py, ub_max.py, ub_max2.py, rot_block.py, stuck_check.py, sph_complete.py (UB / continuum); tri_contacts.py; data sets/, fams/, out/, aws/.

REPORT: falsifier_fans.md (verdict, tables, what would change it).

NEXT: (1) done: compact-star E estimate (dense Σ_0, T → 1, aws/starE.out) — the compact contact star should count its internal antipodal 120° pairs (≈ 0.37 at T = 0.999); (2) report the falsifier verdict; (3) finish P-LB and P-FF at their measured triggers; (4) re-check any certificate open3b exports (DRAT).
