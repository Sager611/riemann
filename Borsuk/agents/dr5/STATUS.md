WORKING
2026-12-02 18:56 UTC (date -u)
Claim: **the upper Open5 interval** — every five-contact K with 3/8 ≤ r < 759/2000 splits into five parts of diameter < 1 (COVERAGE.md:
M5 cases (a) λ_min ≤ 183/2000, (b) some η_m ≤ H₀(r) via T4h′; case (c) DR(r) via Lemma Δ (Σs ≤ 205/277) or the dr5 certificates
(Σs ≥ D″ = 813717991675/2^40 ≤ 205/277): 15-slice cover + 75 LP-method trees, exact).  Status: proved given certified inputs; the D″
certificates are being regenerated in Lean-checkable text form (below).  Compact bridge: none needed (statement for compact K, strict).

Orchestrator review 1617 (START 3): (1) last tree + all exact checks; (2) COVERAGE.md — done; (3) LEAN_IFACE.md v2.1 FROZEN — done
(lean7 reads it; DR5Q.txt committed; ref_check.py = executable spec).

Results (band A):
- Slice [0, 0.26] cell 0 (the last tree): generated per facet after a 10x generator speedup (active-set PSD cuts, cut pruning):
  4 facets 197/239/211/253 leaves, 0 failures, merged (merge_facets.py, 900 leaves, 9,645 PSD rows).
- Exact checks, variant D (p7cert's constant): 74/75 trees CERTIFICATE OK; cover ALL SLICES VERIFIED (13:15).  Found 16:30: v1 Q_j bounds
  used the binary64 values of the decimal slice ends while the cover used exact decimals: ~1e-17 gaps at slice boundaries.  Fixed in the
  D″ variant (qbuild v2: dyadic outer bounds of the decimal slices; tree_rebase.py v2), which supersedes D.
- D″ variant, cover: **ALL SLICES VERIFIED** (17:55; cc_agg.py over aws/ccD (cover_check2.py) + aws/ccD3 (cover_check3.py, the 7 boxes
  that failed by ≤ 7.7e-6 pass with slack ≈ −1e-5)): 4,472 boxes inside Q″_j, the rest empty.
- D″ certificates (Lean format, LEAN_IFACE v3): export_tree.py (DR5TREE 2, per-corner pieces: 1 piece for most corners) +
  export_cover.py, each re-verified by ref_check.py (independent, reads only the text files): 26/75 trees and 17/75 cover chunks done
  so far, all OK (queue qE3 on AWS).  18:56: all 75 trees DR5TREE OK; covers of slices 0-6 pruned (prune_cover.py:
  ~1% of the cuts are referenced) and DR5COVER OK; last 2 cover chunks running.
Prediction (16:58): all 75 D″ trees and 15 covers export and pass ref_check by 2026-12-02 23:00 UTC.  Stop trigger: a tree claim failing
after rounding → re-export that tree with MS 60; failing exactly → regenerate that tree once on Q″_j; a box failing at depth 2 → report.

Bands below 3/8 (secondary, BRIEF "if time remains"; paused for the band-A certificates):
- Found: V2 gives only λ_a ≤ 1 − 2r, > 1/4 below 3/8; the first band-B/C box lists stopped at 1/4.  Fixed: mk_extra_boxes.py appends
  1,391 (B) / 1,469 (C) boxes; LMAX per band in cover_check3/slicelib.  Band B: the extra boxes are feasible (float) and raise facet bounds by
  up to 0.008, so Q_j must grow: aggB2 (all 3,479 boxes), q_subset.py: Q_old ⊆ Q_new on all 15 slices; V-pilot of the old rules on aggB2
  negative on all 75 (slice, cell) (worst −0.0073, numerical).  Running (18:56, queue qB, ≤ 10 processes): 75 trees on aggB2 with D″
  (fast generator) → export_tree → ref_check (DR5Q_B.txt); exact cover with the standard enumeration up to 1 − 2r_lo (2,088 boxes,
  boxes_exact_128_Bstd.pkl) → export_cover.  Prediction: 0 tree failures and every file passes ref_check by 2026-12-03 00:00 UTC.
  Stop trigger: a tree with failures → that slice of band B is reported open (no retuning); a cover box failing at depth 2 → report it.  Band C: float cover 7,381/53,355 boxes.  Band D (77/208 < r < 0.3727): parked
  (numerical pairavg 1.006 at s_01 = 0.79).
AWS: ≤ 12 processes (7 ccD + 5 export queue).
Files: COVERAGE.md, LEAN_IFACE.md (+ LEAN_IFACE_v1.md), METHOD.md, DR5Q.txt, export_dr5q.py, export_tree.py, export_cover.py, ref_check.py,
mk_qE.py, tree_rebase.py, merge_facets.py, qbuild.py, slicetree.py, slice_run.py, tree_check.py, cover_check2/3.py, aws/{trees,tchk,cc,ccD,cert}/.
