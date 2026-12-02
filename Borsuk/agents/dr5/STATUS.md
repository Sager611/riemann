WORKING
2026-12-02 19:09 UTC (date -u)
**Upper Open5 interval: COMPLETE (certified + proved).**  Every five-contact K with 3/8 ≤ r < 759/2000 splits into five parts of diameter
< 1 (COVERAGE.md; reviewer 17:07 UTC: A–C OK, D fixed).  Orchestrator review 1617 (START 3): (1) last tree + all exact checks — done;
(2) COVERAGE.md — done; (3) LEAN_IFACE.md v3 (FROZEN; formats DR5Q/DR5TREE 2/DR5COVER, executable spec ref_check.py) — done, lean7 uses it.

Proof (labels): Lemma R (i) / Lemma P (d) via T4h′(529/8192, [−9/128, 3/32]) [proved/certified, p7cert + crux]; Lemma Δ, Σs ≤ 205/277
[proved from lean4's P7Pow_3795 certificate]; DR(r) with Σs ≥ D″ = 813717991675/2^40 [certified, exact, this agent]:
- cover: 15 slices × 1,911 sorted λ-boxes: ALL SLICES VERIFIED twice — cover_check2/3.py (aws/ccD + aws/ccD3) and export_cover.py +
  ref_check.py (aws/cert/DR5COVER_<j>.txt, 99 MB): 4,472 boxes inside Q″_j, the rest empty;
- trees: 75 LP-method trees (whole direction sphere, no sampling), 56,615 leaves: export_tree.py (exact, multipliers rounded to 2^-40
  and re-verified) + ref_check.py (independent, reads only the text): ALL DR5TREE OK, worst exact piece bound −1.33e-7 (CERT_SUMMARY.md).
  Variant D (p7cert's constant, binary64 slice ends) superseded: ~1e-17 slice-boundary gaps between cover and trees (fixed in D″).
- Compact bridge: closed (statement for compact K; exact strict bounds on closed parameter sets).
Lean (lean7): band5_of, borsuk4_iff_open_dr proved modulo T4hAll, PowDelta5, DRObl; DRObl = these certificates (feasibility being measured).

Band B (secondary, BRIEF "if time remains"; five contacts with 50351/135868 + 1/256 ≤ r ≤ 3/8):
- Fixed (found 16:20): V2 gives only λ_a ≤ 1 − 2r (> 1/4 below 3/8); box lists now go up to 1 − 2r_lo.  The new boxes enlarge Q_j by up to
  0.008 (aggB2; q_subset.py: Q_old ⊆ Q_new); the old rules keep V < 0 on all 75 (slice, cell) (worst −0.0073, numerical).
- Running (18:56, queue qB, ≤ 10 processes): 75 trees on aggB2 with D″ → export_tree → ref_check (DR5Q_B.txt); exact cover with the
  standard enumeration (boxes_exact_128_Bstd.pkl) → export_cover.  Prediction: 0 tree failures, every file passes ref_check by
  2026-12-03 00:00 UTC.  Stop trigger: a tree with failures → that slice of band B is reported open (no retuning); a box failing at depth 2
  → report it.  Band B needs its own Lean chain (Lemma R′, Lemma P (b): T4h′(1311/16384, [−41/1024, 1/16]), T4h′(1199/16384, [−1/16, 17/256])).
- Band C (0.3727 ≤ r ≤ 0.374494): not started beyond a partial float cover; band D (77/208 < r < 0.3727): parked (numerical pairavg 1.006).
Files: COVERAGE.md, LEAN_IFACE.md (+ _v1), METHOD.md (§7), CERT_SUMMARY.md, DR5Q.txt, DR5Q_B.txt, cert_sample/, export_dr5q.py,
export_tree.py, export_cover.py, prune_cover.py, ref_check.py, cert_final.py, mk_qE.py, mk_qB.py, run_queue.sh, tree_rebase.py,
merge_facets.py, qbuild.py, slicetree.py, slice_run.py, tree_check.py, cover_check2/3.py, aws/{trees,ccD,ccD3,cert,certB,treesB2}/.
