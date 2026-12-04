# Brief ple3 — n = 4, Open3: prove the patch list-extension lemma PLE(¼, 0.999) across the row, or refute it exactly

## Context
Read Borsuk/agents/open3b/PLE.md, PATCH.md §8–§11 and STATUS.md (final); Borsuk/agents/crux/S120_note.md and FS_note.md; Borsuk/LEDGER.md.
- **Open3** (Lean): three contacts, 3/10 ≤ r ≤ 1/3. On paper every set with r ≤ 0.3042 splits (Theorem L, agents/chords4). The open part is 0.3042 < r ≤ 1/3.
- **PLE(β, T).**
  - Freeze the exterior (the contacts and the points with |b| ≤ β) with the W-Voronoi colouring.
  - Each patch point (|b| > β) gets the list {0..4} minus the colours of exterior points at distance ≥ T.
  - Claim: the patch graph G_T[patch] is list-colourable.
  - PLE + C1 + compactness give compact Open3 with the uniform margin T.
- **Certified or proved:**
  - C1: the frozen exterior is proper for every r ∈ [0.301, 1/3] (cert_u1p_row.py).
  - L1, L2′: 3, 4 and the own cell are in every list.
  - K4: G_0.999 is K₄-free in Ω₃, so obstructions have ≥ 6 patch points.
  - OB, OB′: PLE fails for β > t* ≈ 0.28694 (exact).
- **The gap:** the patch-side tools (L3 = U2's 90° rule, Lemma BSEP, the residual-configuration search) exist only at r = 1/3. On the row, U2 fails numerically (isosceles r = 0.32: 1.00544 > T²).

## Goal
Prove PLE(¼, 0.999), or PLE(β, T) for some other fixed β < t* and T < 1, for EVERY r ∈ (0.3042, 1/3] and every admissible contact triangle, with the exterior frozen. Or give an exact admissible refutation with the exterior frozen.
- A colouring that changes the exterior does not count.
- The likely route is replacing U2 on the row: a structural lemma for patch neighbourhoods valid off the equilateral crux.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes; label what fails (rule, relaxation, candidate, family).
- Get fresh reviewer verdicts; use exact or interval certificates.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes; the box is being booted now and may need ~10 min).
- Window: until 2026-12-06 10:00 UTC.
