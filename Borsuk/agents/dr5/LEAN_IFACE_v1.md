# LEAN_IFACE — PowDR (ExPowDR on DR) as finite exact checks (agent a research track, for lean4/lean6)

Status: **FROZEN v1 (2026-12-02 13:05 UTC)**.  Changes only by a dated entry under "Changes".  Mathematics: METHOD.md.
Style and conventions follow Borsuk/agents/p7cert/LEAN_CERT.md and Borsuk/agents/lean4/p7lean/INTERFACE.md v2 (cell 0 after relabelling,
e_j = p_{j+1} - p_0, a_j = (|x - p_{j+1}|^2 - |x - p_0|^2)/2, E = Gram(e_j), PR = (01,02,03,04,12,13,14,23,24,34), s_k = 1 - |p_a - p_b|^2).

## 1. Target (Lean text; namespace PowDR; E as in P7Red)
```lean
def powerCellW (W : Fin 5 → ℝ) (p : Fin 5 → E) (i : Fin 5) : Set E :=
  {x | ∀ j, dist x (p i) ^ 2 - W i ≤ dist x (p j) ^ 2 - W j ∧ dist x (p j) ≤ 1}
/-- eta_m > 1/16 for every m: w_m * dist(p_m, conv{p_b : b ≠ m}) > 1/16, via explicit convex combinations. -/
def EtaOK (p : Fin 5 → E) (w : Fin 5 → ℝ) : Prop :=
  ∀ m (μ : Fin 5 → ℝ), (∀ b, 0 ≤ μ b) → μ m = 0 → ∑ b, μ b = 1 → 1 < 256 * w m ^ 2 * dist (p m) (∑ b, μ b • p b) ^ 2
def PowDR : Prop := ∀ (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 183/2000 ≤ w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → 3/8 < r → r < 759/2000 → EtaOK p w → ∃ W : Fin 5 → ℝ, ∀ i, Metric.diam (powerCellW W p i) < 1
```
Use in the route: Mid5 (759/2000) = Lemma R(i) (lam_min <= 183/2000: T4h) + Lemma P with instance (d) (some eta_m <= H0(r): T4h') +
PowDR (else; H0(r) > 1/16 for r > 3/8) + regime lemma (the parts {x : argmin_a |x - p_a|^2 - W_a} cover K, A_i ∩ K ⊆ powerCellW).
The DR -> DR* direct cover is NOT needed (PowDR assumes only lam_min >= 183/2000 and eta > 1/16).

## 2. Proof split (each step: statement, status, Lean obligation)
| step | statement | status | Lean |
|---|---|---|---|
| Delta | five points, pairwise <= 1, sum s <= D => powd:1/4 cells (W = D_a/4) diam < 1 | proved from a DirGoodP certificate (S2 dropped) | variant of P7Red.P7Pow_of_dirGoodP without r >= r0: hypothesis sum s <= D; needs a DirGoodP (1/4) D cover with **D >= D_cover** |
| Label | relabel so that w_0 <= ... <= w_4 | trivial | permutation invariance of all hypotheses |
| V1-V7 | identities, bounds, PSD, eta cuts, McCormick (METHOD.md §2) | proved | algebra (V1: sum_b w_b q_ab = 2r), Gram PSD, dist to a convex combination |
| Cover | sorted config with sum s > D_cover and s_01 in slice j has (s, r) in Q_j | certified (cover_check3.py) | checker DR5COVER over boxes; soundness = weak duality with a box (§4) |
| Trees | (s, r) in Q_j, E(s) > 0, W = W_j(s) => all 5 cells diam < 1 | certified (tree_check.py) | checker DR5TREE; soundness = S5-S11 of LEAN_CERT with c(s) from W_j and Lemma L (§3) |
D_cover = 813717991676/2^40 (p7cert pow_cert_0.3795.txt has exactly this D; lean4's coverP_3795 uses 205/277 < D_cover: either use p7cert's
D or rerun the dr5 cover with D_cover = 205/277).

## 3. Leaf claim (trees) — what the checker verifies
Data per slice j: Q_j rows (integer facet directions c with dyadic beta; -sum s <= -D_cover; dyadic bounds of y = (s, r); dyadic PSD vectors
v giving rows -sum v_a v_b s_ab - (sum v)^2 r <= -sum v_a v_b), rule W_j (dyadic W0 in Q^5, Wm in Q^{5x11}), claimed y-box (dyadic).
Per cell i: T (int/2^24, det != 0), trees over the 4 facets (ax, -1) of [-1,1]^4 (SYM 1), node = N + 8 children | L + 8 corners x (m+, m-),
m = (nu in Q^4_{>=0}, th in Q^4_{>=0}, t00 >= 0), sum th + t00 > 0.
Corner c of leaf (v0, h): x = T u_c, d0 = T v0.  Affine in y: G(x; m; y) (LEAN_CERT S6 with c_j(y) = (W_{p(j+1)}(y) - W_{p(0)}(y))/2),
n(y) = d0'E(s)d0, delta(y) = d0'E(s)(x - d0).  Pieces: rho_0 <= sqrt(n_lo), rho_K >= sqrt(n_hi) (dyadic, K = 6, equal steps), n-range from
the y-box; iota_k = 2/(rho_k + rho_{k+1}); c_k = dmax * max(|1/rho_k - iota_k|, |1/rho_{k+1} - iota_k|), dmax >= |delta| on the y-box;
l_k(y) = rho_k + (n(y) - rho_k^2)/(rho_k + rho_{k+1}) + iota_k delta(y) - c_k.
Claim: for every piece k: max over {y : Q_j rows, rho_k^2 <= n(y) <= rho_{k+1}^2, y in y-box} of G(x;m+;y) + G(-x;m-;y) - l_k(y) < 0,
certified by a dual vector (§4) or by an emptiness proof (phase 1).
Soundness: Lemma L (secant of sqrt; |delta/sqrt n - iota delta| <= dmax max|n^-1/2 - iota|) gives l_k(y) <= <d0,x>_E/|d0|_E on the piece;
S9 (joint convexity of G in (x, m) for fixed s; rule M), S10 (facet covering, SYM 1), S11 (Cauchy-Schwarz) as in LEAN_CERT §1.
Also verified per tree: y-box ⊇ Q_j (22 safe bounds), T invertible, the rule identical for the 5 cells of a slice.

## 4. Safe LP bound (the only numerical primitive; Neumaier-Shcherbina)
For rows A y <= b (and equalities A_eq y = b_eq), a box lo <= y <= hi, any multipliers u >= 0 (u_eq free):
  max c0 + c.y <= c0 + u.b + u_eq.b_eq + sum_k max(e_k lo_k, e_k hi_k),   e = c - A'u - A_eq'u_eq.
Emptiness: phase 1 over (y, t) with rows A y - t <= b, +-(A_eq y - b_eq) - t <= 0, t in [0, 10]: safe bound of max(-t) < 0.
Multipliers are dyadic (binary64 values from HiGHS); all checks in exact rationals.  Certificate files can carry (row, u) lists (sparse,
<= 37 entries) so that a Lean checker needs no LP solver; the Python checkers re-solve the LPs instead (equivalent).

## 5. Cover claim (per slice j, per sorted lambda-box B of width 1/128; boxes enumerated exactly, lam_4 interval derived)
Variables v = (s, r, lam, z) (36), z_ab = lam_b s_ab.  Rows: V1 (equalities), sum lam = 1, sorted lam, -sum s <= -D_cover, McCormick on
z with the current bounds, PSD rows (dyadic v), eta rows (m, dyadic mu in the simplex, rhs uses the current upper bound of lam_m),
bounds: s_01 in slice, 0 <= s_k <= min(23/25, 1 - (1/16)^2/min(hi_a, hi_b)^2), r in [3/8, 759/2000], lam in B.
Steps: OBBT on (s, r, lam) (each new bound = ceil/floor(2^30 * safe bound)/2^30), then: empty (phase 1), or every facet c.s <= beta_c
and r <= rho_j (safe bounds).  Failing boxes are split into 16 sub-boxes (depth <= 2).

## Changes
(none)
