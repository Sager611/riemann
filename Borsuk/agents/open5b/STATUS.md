WORKING
2026-12-03 06:30 UTC (date -u) — agent open5b (n = 4, Open5 upper residual, aligned fan + per-K apex, KKM).

## Current claims
1. DECISION (brief: FAILURE branch). FS_al (Procrustes-aligned regular fan, apex per K) cannot be certified on [0.345, r_B): exact
   KKM witnesses INSIDE R5 at R = 0.3485 (d = 0.14), 0.3498 (d = 0.14), 0.3578, 0.3595, 0.3643, 0.3660, 0.3693, 0.3705 (DRq: r > 77/208,
   exact membership check drq_exact.py). CERTIFIED (kkm_verify_gen.py + kkm_verify_gen2.py, 9/9 under -O; mutations rejected). Review pending.
2. Lemma AL′ (proved, review pending): M = Σ p_t U_tᵀ symmetric PD on H ⇒ the FS_al frame is exactly U.
3. Lemma EQ+ (proved) + Theorem EQ+ (certified): at S3×S2-symmetric configurations exactly four equivariant regular frames exist; all
   four are blocked exactly at R = 0.3485 (d = 0.10), 0.3565 (d = 0.083), 0.3625 (d = 0.03), all in R5: every canonical regular-fan
   selection fails on the upper residual (extends open5's Theorem EQ from 0.3409). 16/16 + 16/16 (two verifiers), mutations rejected.
4. NUMERICAL: inside DRq FS_al is blocked at 0.3705 but not found blocked at 0.371 (best τ = 0.99607, five seeds agree; η-constraint
   binding). Frontier inside R5 ≈ 0.3706–0.371. Light blockers outside R5 (SNAP strip / T4h′ covers) reach r = 0.3745–0.375.

## Running
- drqchain.sh (local): τ_al max inside DRq at r = 0.371 … 0.37449 (prediction: < 1 everywhere, decreasing).
- AWS rot1: rotation search at E1b/E2/E3 (is ANY fixed rotation unblocked there?). Decision: if every rotation is blocked at an R5
  configuration with r ≥ 0.345, frame selection of any kind (also symmetry-breaking) is dead there (numerical NOGO).
- front.sh (local): FS_al frontier at d ≥ 0.02/0.01/0.005 (outside R5 near r_B; record only).

## Files
THEORY.md (Lemma AL′, Lemma EQ+, Theorem EQ+); joint.py, run_cont.py, run_ms.py, run_seed.py, run_r5.py, run_drq.py, front.sh,
drqchain.sh, cert_gen.py, kkm_verify_gen.py, kkm_verify_gen2.py, mutate.py, r5member.py, drq_exact.py, rotblock.py, rotnear.py,
rotsearch.py, symscan.py, symsum.py, symjoint.py, symfront.py, symconf.py, symblock.py, cert_sym.py, eqplus.py, verify_sym.py,
verify_sym2.py, mutate_sym.py; certs/al_*.json (9), certs/eq/ (16 + confs); out/, aws/ (float data).
