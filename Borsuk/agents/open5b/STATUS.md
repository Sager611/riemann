DONE
2026-12-03 07:08 UTC (date -u) — agent open5b (n = 4, Open5 upper residual: aligned fan with per-K apex, KKM). Details: NOTE.md, THEORY.md.

## Answer to the brief (one decision): FAILURE branch
The aligned regular fan with per-K apex (FS_al) CANNOT be certified on the five-contact configurations with 0.345 ≤ r < r_B: exact
admissible KKM blockers (unit pairs strictly inside all five cells for one offset) exist at eight configurations INSIDE R5 with
R ≈ 0.3485 (fat, d = 0.14) … 0.370500000059 (DRq part, r > 77/208, exact membership check). So FS_al has no uniform margin on any part of
R5 containing one of them — in particular not on [0.345, r_B), nor on [r₁, r_B) for any r₁ ≤ 0.3705.

## Claims (status)
1. Theorem AL-R5 — CERTIFIED (certs/al_*.json; kkm_verify_gen.py + kkm_verify_gen2.py, independent, 9/9 under -O; 14 mutations
   rejected by both; exact R5 membership drq_exact.py). Reviewed (reviews 1–3: certificates valid; verifier gaps fixed).
2. Lemma AL′ — PROVED, reviewed: M = Σ_t p_t U_tᵀ symmetric PD on H ⇒ the Procrustes-aligned frame is exactly U (tr(QM) ≤ tr M).
   Every configuration is congruent to such a one (polar decomposition), so searches may fix the frame.
3. Lemma EQ+ — PROVED, reviewed: an S3×S2-symmetric configuration has exactly four invariant regular frames (orbit analysis).
   Theorem EQ+ — CERTIFIED, reviewed: all four have exact blockers at five R5 configurations R ≈ 0.3485, 0.3565, 0.3625, 0.3686, 0.3700
   (certs/eq/, 20 witnesses in R5; verify_sym.py + verify_sym2.py 24/24; mutations rejected): every canonical (equivariant) regular-fan
   selection with apex per K fails there (open5's Theorem EQ stopped at 0.34092).
4. Theorem ATLAS2 — CERTIFIED, reviewed: per-K choice between FS_al and the power diagram of the contacts fails at R ≈ 0.3577, 0.3594,
   0.3673 (certs/atlas/, 25-point witnesses; verify_atlas.py + verify_atlas2.py 3/3; 12 mutations rejected).
5. NUMERICAL: largest radii where FS_al blockers were found, by d: 0.3498 (d ≥ 0.14) … 0.3693 (d ≥ 0.03); inside DRq no T = 1 blocker found
   at ten radii 0.371 … 0.37449 (best-found τ 0.996 → 0.963): FS_al may have room on DRq ∩ [0.371, r_B) (not certified; low decision
   value). At E1b/E2/E3 all 600 sampled fixed rotations each are blocked within numerical tolerance (conjecture: rotation must depend on
   K there). Rigid critical Petersen structures do not seem to explain this (petfit*.py).
Reviews: five fresh reviewer runs (06:28, 06:50, 07:05, 07:08, 07:08 UTC); all gaps were verifier guarantees or wording, fixed; certified
and proved content without gaps; last wording fix after review 5 ("The blockers examined at E1b and E2 resemble …").

## Suggested TREE/NOGO lines (see NOTE.md "Suggested lines")
- NOGO (certified): FS_al on the upper residual — exact witnesses inside R5 at R ≈ 0.3485 … 0.3705 (fat d = 0.14; DRq ≈ 0.370500000059);
  Lemma AL′ — agents/open5b/NOTE.md.
- NOGO (certified): every canonical (S3×S2-equivariant) regular-fan selection, apex per K, fails at R5 configurations R ≈ 0.3485 … 0.3700
  (Lemma EQ+, 20 witnesses) — extends Theorem EQ from 0.34092 — agents/open5b/THEORY.md.
- NOGO (certified): per-K choice between the aligned fan and the power diagram (2-frame atlas) — witnesses at R ≈ 0.3577, 0.3594, 0.3673.
- NOGO (numerical): fixed rotations at R ≈ 0.3485, 0.3565, 0.3625 — all 600 sampled rotations each blocked (conjecture: K-dependent
  rotation needed there).
- TREE (numerical): FS_al: no blocker found on DRq at 0.371 … 0.37449; Open5 residual for every certified fixed-frame family is (0.301, ≈0.3705].
- Next-node suggestion: K-dependent rotations or finite atlases of frames (≤ 10m-point KKM witnesses); certifying FS_al on
  DRq ∩ [0.371, r_B) only matters if (0.301, 0.371) gets a rule.

## Files (Borsuk/agents/open5b/)
NOTE.md, THEORY.md, STATUS.md; certs/al_*.json (9), certs/eq/ (24 certificates + confs + float solutions), certs/atlas/ (3);
verifiers kkm_verify_gen.py, kkm_verify_gen2.py, verify_sym.py, verify_sym2.py, verify_atlas.py, verify_atlas2.py, drq_exact.py;
mutation tests mutate.py, mutate_sym.py, mutate_atlas.py; generators cert_gen.py, cert_sym.py, cert_atlas.py, eqplus.py, symconf.py;
searches joint.py, joint2.py, run_cont.py, run_ms.py, run_seed.py, run_r5.py, run_drq.py, front.sh, drqchain.sh, symscan.py, symjoint.py,
symfront.py, symblock.py, rotblock.py, rotnear.py, rotsearch.py, rotrecheck.py, atlas.py, petfit.py, petfit2.py, mech.py, inspect_sol.py,
r5member.py, r5float.py, dcheck.py, symsum.py; out/, seeds/, aws/ (float data, regenerable).
Verify everything: cd Borsuk/agents/open5b && python3 -O kkm_verify_gen.py certs/al_*.json && python3 -O kkm_verify_gen2.py certs/al_*.json
&& python3 -O verify_sym.py certs/eq/*_cert_*.json && python3 -O verify_sym2.py certs/eq/*_cert_*.json && python3 -O verify_atlas.py
certs/atlas/*.json && python3 -O verify_atlas2.py certs/atlas/*.json && python3 drq_exact.py certs/al_drq_03705.json
