# ExPowDR on DR(r) by slice polytopes and LP-method certificates (agent a research track)

Labels: **proved** (argument below), **certified** (exact re-check of every LP bound, script), **numerical**.  Notation as in
p7cert's LEAN_CERT.md / R5_reduction.md / DR_note.md.  Five-contact K: compact, diam K <= 1, minimal ball B(o, sqrt r),
3/8 < r < 0.3795, contacts p_0..p_4 on the sphere, o = sum lam_a p_a (lam > 0), s_ab = 1 - |p_a - p_b|^2 >= 0, D_a = sum_b s_ab.
DR*: lam_min > 183/2000, eta_m > H0(r) for all m, no certified T4h' instance applies directly (DR_note Result 2).

## 1. Lemma Delta (proved; reading of the P7Pow(0.3795, 1/4) certificate)
Let D = 813717991676/2^40 (= 0.74007220216...; the D line of pow_cert_0.3795.txt).  The lemma holds for every D' <= D a fortiori;
the Lean chain uses lean4's P7Pow_3795 certificate with D = 205/277 (< D by 5.6e-13), so §3-§4 are also certified with
D'' = 813717991675/2^40 <= 205/277 (§7).  For ANY five points p_0..p_4 in R^4 with
s_ab >= 0 and sum_{a<b} s_ab <= D, the powd:1/4 power cells {x : |x-p_i|^2 - D_i/4 <= |x-p_j|^2 - D_j/4, |x-p_j| <= 1 for all j}
have diameter < 1.
*Proof.* LEAN_CERT S1-S11 with S2 replaced by the hypothesis sum s <= D: S2 is the only step that uses r >= r0 (it derives
sum s <= D); S3 (barycentric beta in Delta(D)), S4 (E(s) = sum beta_v E(s_v) > 0: affine independence), S5-S11 use only s in Delta(D),
the five points and the weights D_a/4 (affine in s).  The vertex set {0, D e_k} is invariant under relabelling, so the certificate for
cell 0 covers every cell (as in P7Pow).  Every x in K lies in the cell of argmin_a(|x - p_a|^2 - D_a/4) and in all B(p_b, 1).  QED
Hence a five-contact K with sum s <= D splits (any r).  Remaining region: **R' = DR(r) ∩ {sum s > D}.**

## 2. Labelling and valid relations (proved; for every K in R' = DR(r) ∩ {sum s > D}, 3/8 < r < 0.3795)
Label the contacts so that lam_0 <= lam_1 <= ... <= lam_4 (sorted labelling; ties arbitrary).  Variables y = (s, r).
(V1-V3, V5-V7 hold on all of DR(r); V4 holds on R' only — configurations with sum s <= D are handled by Lemma Delta.)
- (V1) sum_{b != a} lam_b s_ab + 2r + lam_a = 1 for every a (R5_reduction R0(a)).
- (V2) sum lam = 1; 183/2000 <= lam_a (DR); lam_a <= 1 - 2r < 1/4 (V1, s >= 0).
- (V3) 3/8 < r < 0.3795.  (V4) sum s > D (R').  (V5) s_ab <= 1 - (1/16)^2/min(lam_a, lam_b)^2: eta_m <= lam_m |p_m - p_k| for k != m and
  eta_m > H0(r) > 1/16 for r > 3/8 (R5_reduction, Corollary M5: H0(3/8+) = 0.062528...).
- (V6) PSD: v'G v >= 0 for every v in R^5, G_aa = r, G_ab = r - (1 - s_ab)/2 (G = Gram matrix of p_a - o).
- (V7) eta cut: for m, T = {a != m}, mu in the simplex on T: sum_k mu_k q_mk - sum_{k<l} mu_k mu_l q_kl = |p_m - sum mu_k p_k|^2
  >= dist(p_m, conv T)^2 = eta_m^2/lam_m^2 > (1/16)^2/lam_m^2   (q = 1 - s).
- McCormick: z_ab := lam_b s_ab with lam_b in [l, u], s_ab in [sig, tau]: (lam_b - l)(s_ab - sig) >= 0, (u - lam_b)(tau - s_ab) >= 0,
  (u - lam_b)(s_ab - sig) >= 0, (lam_b - l)(tau - s_ab) >= 0, each linear in (lam_b, s_ab, z_ab); then (V1) is linear in (s, r, lam, z).

## 3. Cover lemma (certified by cover_check2.py, failures re-checked by cover_check3.py; float runs aws/cov7)
Slices: s_01 in [t_j, t_{j+1}], t = 0, 0.26, 0.30, 0.34, ..., 0.78, 0.92 (15 slices; s_01 <= 0.92 by V5).
Boxes: lam_0..lam_3 on the grid of width 1/128 (lam_a in [g, g + 1/128] ∩ [183/2000, 1/4], sorted), lam_4 in
[max(1 - sum hi, lo_3, 183/2000), min(1 - sum lo, 1/4)]: every sorted lam with sum 1 lies in a box.
For box B and slice j, P_{B,j} = {(s, r, lam, z) : V1 (McCormick), V2 with lam in B, V3 (closed), V4 (>= D), V5 (with hi), slice,
V6/V7 cuts, verified OBBT bounds}.  Claim per (B, j): P_{B,j} empty, or every facet c.s <= beta_{j,c} and r <= rho_j hold on it.
Each claim is an LP; it is accepted only after an exact safe dual bound (Neumaier-Shcherbina: for any y >= 0,
max c.v <= y.b + sum_k max(e_k lo_k, e_k hi_k), e = c - A'y, computed in Fractions) and emptiness by a phase-1 LP with the same check.
The float LP only proposes y: it is solved on the rows widened by 1e-9 (degenerate slivers), the bound is always checked on the true rows;
an OBBT step without a verified bound keeps the previous bound (cover_check3.py).  cover_check3.py also uses an exact face QP for the eta
cuts and splits a failing box into 16 sub-boxes (depth <= 2).
**Lemma C (cover).** Every K in R' (sorted labelling) with s_01 in slice j has (s, r) in Q_j := {slice, sum s >= D, 0 <= s <= 0.92,
c.s <= beta_{j,c} (65 directions), 3/8 <= r <= rho_j}.

## 4. Certificate lemma (LP method; certified by tree_check.py)
Rule W_j(s) = W0 + Wm s (dyadic): heavy a in {2,3,4}: W_a = BH D_a; light a in {0,1}: W_a = BL (D_0 + D_1)/2 + GL D_a + KAP s_01 + K0.
Cell i relabelled to 0 (perm [i, others]); E(s), eps(s), c_j(s) = (W_{p(j+1)} - W_{p(0)})/2 affine in s (LEAN_CERT S5).
For a direction x and multipliers m = (nu, th, t00) >= 0, T' = sum th + t00 > 0, G(x; m; s) (LEAN_CERT S6) is affine in s.
Leaf (centre v0, half-width h, corners u_c, x_c = T u_c, d0 = T v0), multipliers m_c^+, m_c^- per corner (rule M).
Leaf claim per corner c and piece k: max over y in Q_j ∩ {rho_k^2 <= n(y) <= rho_{k+1}^2} of
   G(x_c; m_c^+; y) + G(-x_c; m_c^-; y) - l_k(y)  <  0,
where n(y) = d0'E(s)d0, delta(y) = d0'E(s)(x_c - d0), rho_k dyadic with [rho_0^2, rho_K^2] ⊇ range of n on the y-box of Q_j, and
   l_k(y) = rho_k + (n - rho_k^2)/(rho_k + rho_{k+1}) + iota_k delta - dmax |1/rho - iota_k|_max,   iota_k = 2/(rho_k + rho_{k+1}),
dmax >= |delta| on the y-box.  **Lemma L.** l_k(y) <= <d0, x_c>_E/|d0|_E = sqrt n + delta/sqrt n on the piece: secant of the concave
sqrt on [rho_k^2, rho_{k+1}^2]; |delta/sqrt n - iota_k delta| <= dmax max_piece|n^-1/2 - iota_k| (monotone, endpoints).
Then for every real configuration in Q_j: F_s(corner c) = G+ + G- - <d0,x_c>_E/|d0|_E < 0 at all 8 corners; by S9 (joint convexity of G in
(x, m) for fixed s, multilinear weights) F_s < 0 on the whole patch; S10 (covering of the cube facets, SYM 1), S11 => diam(cell) < 1.
Pieces cover the range of n on Q_j, so every real configuration lies in some piece.

## 5. Theorem (target)
3/8 < r < 0.3795: every five-contact K in DR(r) splits into five parts of diameter < 1 by a power diagram of its contacts:
Lemma Delta if sum s <= D, else (sorted labelling) the slice j of s_01, Lemma C and the 5 certified trees of slice j with rule W_j.
No finite-to-compact bridge is needed (statement for compact K; each part strictly < 1).

## 7. Results, variants and reproduction (band A)
- **Variant D″ (final; composes with lean4's P7Pow_3795, D = 205/277):** Q″_j = Q_j with Σs ≥ D″ = 813717991675/2^40 and with the slice
  bounds replaced by dyadic outer bounds of the exact decimal slices (qbuild.py v2).  Trees: aws/trees (75, incl. slice [0, 0.26] cell 0
  merged from 4 facet runs, merge_facets.py) rebased by tree_rebase.py v2 (only the Σs right side, the bounds and the y-box change; every
  leaf re-verified).  Certificates in Lean-checkable text (LEAN_IFACE.md §3–§5): export_tree.py, export_cover.py (exact, multipliers
  rounded to 2^-40 and re-verified), checked independently by ref_check.py (reads only the text files).
- **Variant D (p7cert's constant, 813717991676/2^40):** cover ALL SLICES VERIFIED (cc_agg.py over aws/cc, cc3, cc3local), 74 of 75 trees
  CERTIFICATE OK (aws/tchk).  Superseded: its Q_j bounds were the binary64 values of the decimal slice ends, which differ from the
  cover's exact decimals by ~1e-17 (a gap at each non-dyadic slice boundary); D″ fixes this.
- Reproduction: Q_j: qbuild.py from out/agg_<T0>_<T1>.npz (coverbb2.py + cov_agg.py; exact data in DR5Q.txt).  Trees: slice_run.py
  T0 T1 AGG RULE t CELL 30000 1 OUT.pkl (rules_v1.json; DR5_FACETS for facet runs), tree_check.py PKL AGG.  D″: env DR5_DNUM=813717991675,
  tree_rebase.py, cover_check2.py / cover_check3.py, export_*.py, ref_check.py DR5Q.txt FILES (queue: mk_qE.py, run_queue.sh).
- Falsification of ref_check.py (t_falsify_ref2.py, samples of slice 14): a facet bound lowered by 0.01, the rule's KAP changed, ρ lowered by
  2^-10, a negative multiplier, and a y-box below the polytope are each rejected; random perturbations of single multipliers often still
  pass (the claims have slack and any valid multipliers give valid bounds) — not a soundness issue (t_falsify_ref.py).
- Generator note (untrusted code): slicetree.py v2 uses an active set of PSD cuts and stores only the cuts present at the y-box computation
  and those binding in its recorded check LPs (≈ 10x faster on slice [0, 0.26]; the checker re-solves every LP on the stored cuts).

## 6. Reviews
- 2026-12-02 ≈13:02 UTC, fresh review reviewer: GAPS — only the quantification of V4 (holds on R', not on all of DR; METHOD restricted it already;
  Lemma Delta covers the rest; "does not affect §5").  Wording fixed in §2.
- 2026-12-02 ≈13:04 UTC, fresh review reviewer, per point: (A) Lemma Delta OK, (B) V1-V7/McCormick OK, (C) Lemma L OK, (D) leaf argument OK,
  (E) safe LP bound and phase-1 emptiness OK, (F) theorem logic OK (sorted lam_0 <= 1/5, so s_01 <= 1 - (5/16)^2 = 231/256 < 0.92).
  **OVERALL NO GAPS.**
- 2026-12-02 17:07 UTC, fresh review reviewer on COVERAGE.md, LEAN_IFACE.md v2.1 and the slice-boundary fix: (A) case split, endpoints, arithmetic OK;
  (B) case (a) via T4h′(529/8192, [−9/128, 3/32]) (ρ₅ = 1225500/3301489 > ρ₀, d4 decreasing) and witness μ in case (b) OK; (C) slice-boundary
  fix complete (cover conclusion ⇒ BOUNDS, PSD rows, YCERT ⇒ YBOX) OK; (D) GAP: the format must require r1 > 0 (0 < r0 ≤ r1) — fixed in
  LEAN_IFACE v2.2 and ref_check.py.
