WORKING
2026-12-02 11:56 UTC (date -u)
Claim (in progress): ExPowDR on DR*, 3/8 < r < 0.3795: every five-contact K in DR* splits by a power diagram of its contacts with an
affine weight rule per s_01-slice; proof = Lemma Delta (P7Pow certificate) + 15-slice cover (lambda-box LP relaxations) + LP-method trees.
Milestone (11:55): on all 13 rigorous slice polytopes Q_j computed so far, the LP-method value is negative in every sampled direction for all
5 cells with per-slice tuned rules (worst -0.0106, slice s_01 in [0.74, 0.78]; typical worst cell -0.013..-0.03).  Pending: slices
[0.50, 0.54] (cover chunk running) and [0.78, 0.92] (tuning).
Results:
- PROVED (reading of p7cert's P7Pow(0.3795, 1/4) certificate; reviewer pending): S2 (sum s <= D) is the only use of r >= r0, so the
  certificate proves: ANY five points with pairwise distances <= 1 and sum_{a<b} s_ab <= D = 813717991676/2^40 = 0.74007... have powd:1/4
  cells of diameter < 1.  Reduction: DR* -> R' = DR* ∩ {sum s > D}.
- NUMERICAL (cover runs aws/cov7, float LP; exact re-check pending): with sorted lambda (lam_0 <= ... <= lam_4), R' ⊂ ∪_j Q_j, 15 slices of
  s_01 = s(two lightest contacts) covering [0, 0.92]; per slice 8-546 feasible lambda-boxes of width 1/128 (of 1,911); s_01 <= 0.785.
- Method: Q_j = {slice, sum s >= D, c.s <= beta_c (65 facet directions), r <= rho_j} + PSD cuts; rule (sorted labelling) heavy a:
  W_a = BH D_a, light a in {0,1}: W_a = BL (D_0 + D_1)/2 + GL D_a + KAP s_01 + K0, tuned per slice; leaf claims = LPs over Q_j with
  the RHS <d0,x>_E/|d0|_E bounded below by secant(sqrt n) + delta/sqrt(n_r) - c on 6 pieces of n (loss < 0.001).
Next: trees for 75 (slice, cell) pairs on AWS; exact checker (re-solve LPs, verify safe dual bounds in Fractions); METHOD.md; reviewer.
Prediction (11:56): trees <= 5,000 leaves each, all 75 complete with 0 failures; checker passes.  Stop trigger: any tree with failures at
patch half-width 2^-9 after one rule re-tune -> split that slice in two; if still failing, report the slice as open.
Files (Borsuk/agents/dr5/): STATUS.md, dr5lib.py, slicelib.py (relaxation), covlib.py, coverbb2.py (cover per box), cov_agg.py,
slicetree.py (LP-method trees), slice_run.py, tune_rule.py, slice_pilot.sh, celldiam.c (numerical diameters), out/, aws/ (cov7, pilot).
