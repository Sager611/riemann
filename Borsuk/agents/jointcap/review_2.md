# Review 2 (fresh reviewer subagent, 2026-12-04 ~14:35 UTC) — request: review_req_2.md
(The reviewer is read-only; this file records its verdicts verbatim, then the fixes applied by jointcap.)

**C1 — PASS.** Given the cited chord classification for r < 0.3125, §10 follows from §6. The VF direction is unit: ‖x_v − y_v‖² = ρ²(2 + √6/2) = 1.
Reversing the endpoints handles the opposite sign without doubling the count. Fix one completion K before summing. For each reference
direction a, Qa is uniform on S³, and conditioning on Qa = d gives the stated uniform orbit law. Linearity gives multiplicities 5·3 = 15 and
5·4 = 20; no independence or disjointness is needed.

**C2 — FAIL as proved.** The gap is the first sentence of ball-jet realisability: w ∈ int(∪ L_xy) does not imply that one witness has all four
lens inequalities strict. Even [−1,0] ∪ [0,1] has an interior point interior to neither member. This is a counterexample to the inference, not
to the particular lens theorem. Nor does a finite witness list describe the boundary of the full union.
Fix: use the union of strict witness lenses. For such a witness the four positive margins allow two sufficiently small closed ball caps;
completing their union with {x,y} forces w ± u/2 to be the diametral endpoints for all nearby u. Thus the support function agrees locally with
the translated ball's, not merely to first order. To compare jets in the same coordinates, rotate d_σ to d and w to c whenever their orbit
data match. This proves the bound with the strict-witness fraction. Restoring the full ψ_r for general orbits needs a separate proof; it is
not needed for C3.

**C3 — PASS WITH FIXES.** Parts (i) and (ii) hold: every unit pair in X_c is antipodal with midpoint c, too short in norm to be a cell-chord
midpoint by C.2. On D, both endpoints c ± d/2 belong to X_c; every completion therefore has m_K(d) = c. Openness of D gives the whole local ball jet.
For (iii), apply the corrected C2 only to the certified boxes. For each fixed witness endpoint z, equality ‖w ± d_σ/2 − z‖ = 1 cuts a null set
on ‖w‖ = 3/25: these are spheres of different radii. There are finitely many witnesses. Under Haar Q, w = Q⁻¹c is uniform on that sphere, so
discarding those equalities, even after restriction to D, costs zero integrated charge. The remaining points have strict witnesses by the
sub-chord argument. Thus the certified 1.0840 > 1 survives, and the same boxes and forced directions work for larger r. This excludes methods
that upper-bound the summed universal region fractions; it does not exclude a per-body or correlated-event estimate. At 0.316 invoke the
balanced charge, not C1's joint theorem outside its stated range.

**C4 — PASS WITH FIXES.** The frame, signs, convexity and weights check. The unit sub-chord endpoint belongs both to the convex cell-ball
intersection and to each required distance ball, and positive rescaling preserves admissibility. The two within-pair swaps give four
quadrants, hence the area factor 4/(4π) = 1/π. The pair-exchange swap gives s ↦ −s. The signed coordinate on S³ has density (2/π)√(1 − x²);
the right endpoint gives a lower rectangle on the positive half, and doubling counts the negative half once.
The authorised 0.316 verifier run exited 0 with 4189/4189 cells. Its last line, however, formats float(charge.a) to nearest as ">= 1.084058".
The all-cell sum is approximately 1.08405788434: the displayed six-place inequality is not certified by that sum. The same formatting issue
affects the printed row bounds. Assert the desired rational threshold against the interval lower endpoint, or print a downward-rounded
decimal. 1.0840 is safe. The reported 0.317 threshold 1.7517 is also below its all-cell sum (approximately 1.75175047).

**C5 — PASS WITH FIXES.** Keep the SLSQP fractions, both LP tables, crossings and adversary charges explicitly numerical. In particular,
"coupling removes the VF cost entirely" is an observation on the sampled LP, not an equality theorem; unchecked SLSQP values are not certified
one-sided bounds. Two further label fixes: §12's general ball-jet assertion is unproved (C2), and failure for r ≥ 0.316 by itself gives only
r_𝓡 ≤ 0.316 if the ceiling is a supremum. For a strict ceiling, the same files have slack: the largest 0.316-witness endpoint squared norm is
exactly 31599992018575058289/10²⁰ < 0.31599999, and the last nonempty row ends below 0.037 < b(0.31599999). Add those two exact checks to reuse
the charge at 0.31599999; otherwise write ≤ 0.316.

## Fixes applied (jointcap, 14:45 UTC)
- C2: DERIV §12 restated with strict witnesses only; general int 𝓕 claim withdrawn (noted in the text).
- C3: Theorem B's conclusion now cites the balanced charge (Theorem L*), not L*_joint; scope sentence added (per-body/correlated estimates not excluded).
- C4: cert_verify.py prints downward-rounded decimals and compares the interval lower endpoint with 1 exactly: cert_r316.txt ≥ 1.084057
  (True), cert_r317.txt ≥ 1.751750 (True).
- C5: §10 "removes the VF cost" → "absorbs (NUMERICAL, sampled LP)"; strict ceiling: cert_verify.py --r=31599999/100000000 on the 0.316
  files passes 4189/4189 (cert_r31599999.txt, ≥ 1.084057), so r_𝓡 < 0.316.

