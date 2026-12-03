DONE
2026-12-03 05:08 UTC (date -u)
Agent open5 (n = 4, Open5 below 3/8, residual R5). Main files: NOTE.md (summary, region map), KKM.md, KKM_ALIGNED.md, BANDB.md, THEORY.md.

ORCHESTRATOR (repo hygiene, my omission): commits a481875b/d3bf48a3 picked up my regenerable band-B outputs — 210 tree pickles and
195 certificate .txt files (86 files > 5 MB, ≈ 1.3 GB) plus bin/*.so. They are now gitignored (Borsuk/agents/open5/.gitignore) but still
tracked; please untrack in your next commit: git rm -r --cached --quiet 'Borsuk/agents/open5/aws/bandB/certB/*.txt'
'Borsuk/agents/open5/aws/bandB/treesB2/*.pkl' 'Borsuk/agents/open5/bin/*'  (keep the small .ok/.done/.log markers; regenerate the data with
bandB/mk_qB5.py + runB.sh + cert_final_B.py).

## Answer
No uniform-margin rule for the whole residual R5 was found. R5 shrinks to (0.301, r_B) (band B certified); the decision asked by review 0413
is made (frame selection refuted, now for every canonical regular-fan selection); every contact-level rule family is dead in the core.

## Claims (status)
1. Theorem KKM — PROVED (reviewer NO GAPS after the wording fix "at most 10 points"; KKM.md). A fixed frame with offsets chosen after seeing K
   fails on K iff one offset puts a far pair of K into all five cells iff it fails on ≤ 10 points; exact finite failure/success criterion.
   Remark 3 (coloured cells: success criterion via ≤ 2n-point structures) — proved, not separately reviewed.
2. Theorem PowK — CERTIFIED + reviewed: at the twelve PowAll configurations (r = 0.3 … 0.3705) an exact 15-point K* with five exact unit pairs
   defeats every power diagram of the contacts (weights chosen after seeing K*, any tie-breaking); plus r = 0.371 (drq_0.371, outside every
   T4h′ cover) with margin ≤ 1.7·10⁻⁵. Two independent exact verifiers (kkm_verify.py, kkm_verify2.py: 13 VERIFIED, -O), mutations rejected.
3. DECISION (review 0413, START 2): frame-selection rule EXHIBITED / refuted on R5 — KKM_ALIGNED.md.
   - FS_al (Procrustes-aligned regular fan, apex per K): Lemma AL (contacts sCU_t, C symmetric circulant, 2|a|+2|b| < 1 ⇒ aligned frame = U
     exactly) + exact witnesses at nine D5-symmetric configurations r = 0.3035 … 0.3409 (kkm/d5/cert_al_*.json). Reviewer: A–D OK, E (wording)
     fixed.
   - Theorem EQ: every D5-invariant regular frame is one of ±U, ±F (Lemma EQ), so every equivariant (canonical) regular-fan selection picks one
     of them; all four are blocked exactly at r = 0.3125, 0.3319, 0.3409 (kkm/d5/cert_eq_*.json, 12 VERIFIED). Reviewer: NO GAPS.
   - Not proved: symmetry-breaking contact-chosen rotations or K-dependent rotations fail (numerically all tested fixed rotations fail at
     r ≤ 0.345; fans per K keep 8–15 % room; agent fanwit: no finite witness theorem for them).
4. Band B — CERTIFIED + PROVED (BANDB.md, CERT_SUMMARY_B.md): every five-contact K with r_B = 3256431/8695552 ≈ 0.374494 ≤ r ≤ 3/8 splits
   (dr5's COVERAGE_B case split reviewed NO GAPS; dr5 pipeline re-run: 75/75 DR5TREE OK, 72,099 leaves, worst piece bound −9.28·10⁻⁸; 15/15
   DR5COVER OK; independent run audit CERTIFIED RUN OK). Compact bridge: not needed (statement for compact K, strict compact parts).
5. NUMERICAL: KKM thresholds τ (kkm/map): regular contacts τ = 1 for r ≤ 0.32; adversarial configurations τ_al = τ_pow = 1 up to 0.345;
   aligned fan + per-K apex alive from ≈ 0.342 (D5 family) / 0.355 (adversarial; τ 0.938–0.997), power diagrams per K dead up to 0.371.
   Free apex cuts union-bound failure 3–11× on the worst admissible sets of all rows (e.g. P ≤ 0.36 at T = 0.99 where E = 1.32), but on ub's
   Hopf barrier field it still fails ≤ 93 % of rotations: no escape from the Lemma-M barrier (no UB reopening trigger; THEORY.md).
6. NEGATIVE pilots (numerical): contact-determined lens power diagrams (15 sites, all 4368 Petersen list colourings) ≥ 1.06 at r = 0.31;
   coarse zone colouring; Shor+RLT SDP relaxation of the KKM blocking problem (feasible at T = 1 where τ = 0.936); KKM fan CEGAR (attacker
   stuck early, weaker than low5's); symmetric and random atlases of 2–4 rotations jointly blocked (≥ 0.9945).
7. THEORY.md: Lemma PB (exactly 27 Petersen blocking structures: 15 double stars, 12 five-cycles; enumeration), Lemma S (apex shift, first
   order: δ_eff(t) = δ − 2s₀⟨Qv_t, c⟩ − |c|²), Conjecture F (free-apex union bound) with its barrier check.

## Suggested lines
- LEDGER new row: "m = 5, r_B ≤ r ≤ 3/8 (r_B = 3256431/8695552 ≈ 0.374494) | dr5's band-B power cells + T4h′ (a), (b) + Lemma Δ | certified +
  proved (open5 re-run; 75 trees + 15 covers, ref_check; case split reviewed; run audit) | agents/open5/BANDB.md | Lean: pending (lean7 pipeline,
  band-B constants) | —". Residual row: "(0.301, r_B)".
- LEDGER tools: "Theorem KKM (fixed-frame rules with per-K offsets ⟺ no ≤ 10-point blocker; proved, reviewed)".
- NOGO (proved/certified): "Set-dependent power diagrams of the contacts in Open5 — every weight vector chosen after seeing K fails, any
  tie-breaking: exact 15-point sets at 13 configurations r = 0.3–0.371 (PowK) — agents/open5/KKM.md".
- NOGO (proved/certified): "Canonical frame selection in Open5 — the aligned regular fan and every D5-equivariant regular fan (±U, ±F), apex
  per K, fail at D5-symmetric configurations r = 0.3035–0.3409 (exact KKM witnesses; Lemmas AL, EQ; reviewed) — agents/open5/KKM_ALIGNED.md".
- NOGO (numerical): "Fixed rotations with per-K apex at r ≤ 0.345 (adversarial and near-regular five-contact configurations) blocked at T = 1;
  free apex does not escape the Hopf (Lemma-M) barrier."

## Files
NOTE.md, KKM.md, KKM_ALIGNED.md, BANDB.md, CERT_SUMMARY_B.md, THEORY.md; kkm_block.py, kkm_atlas.py, kkm_cert.py, kkm_certx.py, kkm_verify.py,
kkm_verify2.py, kkm_falsify.py, kkm_cert_hyp.py, kkm_verify_hyp.py, kkm_hyp_checks.py, d5conf.py, d5frames.py, ratconf.py, rotopt.py, kkm_sdp.py,
freeapex.py, hopf_free.py, fancegar.py, petblock.py, lpd.py, zonecol.py, pcell.c, pc.py; kkm/ (certificates, solutions, maps), bandB/
(mk_qB5.py, runB.sh, qB5.txt, cert_final_B.py, bandB_falsify.py), aws/bandB/ (certificate markers; data gitignored); fd.py/fastdiam.c/geom5.py
(copies of low5's).
