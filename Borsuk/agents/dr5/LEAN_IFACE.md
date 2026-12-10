# LEAN_IFACE v2 — upper a research track (3/8 ≤ r < 759/2000) in Lean: Lemma Δ, a research track certificates, M5 chain (agent a research track, for a research track)

Status: **FROZEN v3 (2026-12-02 17:30 UTC)** (v2 16:37 UTC; v3 = DR5TREE format 2, per-corner pieces; dated entries under "Changes").  Changes only by dated entries under "Changes".  v1 (13:05 UTC) is superseded (LEAN_IFACE_v1.md).
Mathematics: COVERAGE.md (case split), METHOD.md (§1 Lemma Δ, §2 relations, §3 cover, §4 trees), p7cert R5_reduction.md (Lemmas R, P, S4, T4h′).
Conventions as p7cert LEAN_CERT.md and lean4 p7lean/INTERFACE.md v2: PR = (01,02,03,04,12,13,14,23,24,34), q_k = |p_a − p_b|², s_k = 1 − q_k,
D_a = Σ_{k ∋ a} s_k, y = (s_0..s_9, r) ∈ ℝ¹¹.  All certificate numbers are decimal integers (scale given per field).

## 0. Lean targets (namespace Settle4, definitions of lean6 Route6.lean)
```lean
theorem open5_upper : ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
    3/8 ≤ R ^ 2 → R ^ 2 < 759/2000 → ContactRep K c R 5 → Splits K
theorem P7Rule_38 : P7Rule (3/8)      -- R² ≥ 759/2000: P7Rule_of_P7Pow (759/2000) (1/4) P7Pow_final; else open5_upper
```
Then borsuk4_of_types with r₅ = 3/8 leaves only Open5 (3/8) (five contacts, 3/10 ≤ R² < 3/8).  Endpoint r = 3/8 is INCLUDED (ContactRep 5
is a hypothesis); r = 759/2000 belongs to P7Pow.  ¬ContactRep 3/4 are not needed (rep_bound excludes them for R² > 3/8 anyway).

## 1. Case split (COVERAGE.md), with ContactRep K c R 5 = (p, w): affinely independent, p a ∈ K, |p a − c| = R, w > 0, Σw = 1, Σ w•p = c; r = R²
- (a) ∃ m, w m ≤ 183/2000  →  T4h′(529/8192, [−9/128, 3/32]) on T = {a ≠ m}  (§7).
- (b) ∃ m, ∃ μ ∈ Δ (μ m = 0), with η := w m · dist(p m, Σ μ b • p b): η ≤ 9/128 ∧ η² ≤ r − 25105/67652  →  T4h′ instance (d)  (§7).
- (c) otherwise: all w ≥ 183/2000 and **EtaOK** (η > 1/16 for every m, μ: if η ≤ 9/128 then η² > r − 25105/67652 ≥ 3/8 − 25105/67652
  = 2116/541216 > 1/256)  →  `expow_dr` (§2) → W with all powerCellW diam < 1 → Splits (regime lemma, as lean6 P7Rule_of_P7Pow with W).
Non-strict hypotheses suffice everywhere (stronger theorems): use 183/2000 ≤ w and 1 ≤ 256 w² dist² below.

## 2. ExPowDR statements (new; namespace PowDR or inside Settle4)
```lean
def powerCellW (W : Fin 5 → ℝ) (p : Fin 5 → E) (i : Fin 5) : Set E :=
  {x | ∀ j, dist x (p i) ^ 2 - W i ≤ dist x (p j) ^ 2 - W j ∧ dist x (p j) ≤ 1}
def EtaOK (p : Fin 5 → E) (w : Fin 5 → ℝ) : Prop :=
  ∀ m (μ : Fin 5 → ℝ), (∀ b, 0 ≤ μ b) → μ m = 0 → ∑ b, μ b = 1 → 1 ≤ 256 * w m ^ 2 * dist (p m) (∑ b, μ b • p b) ^ 2
theorem delta_pow (p : Fin 5 → E) (hd : ∀ a b, dist (p a) (p b) ≤ 1)
    (hs : ∑ a : Fin 5, ∑ b : Fin 5, (if a < b then 1 - dist (p a) (p b) ^ 2 else 0) ≤ 205/277) :
    ∀ i, Metric.diam (powerCell (1/4) p i) < 1          -- lean4's powerCell (W = D_a/4)
theorem expow_dr (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ) (hpo : ∀ a, dist (p a) o ^ 2 = r)
    (hpd : ∀ a b, dist (p a) (p b) ≤ 1) (hw : ∀ a, 183/2000 ≤ w a) (hw1 : ∑ a, w a = 1) (hwo : ∑ a, w a • p a = o)
    (hr0 : 3/8 ≤ r) (hr1 : r ≤ 759/2000) (heta : EtaOK p w) : ∃ W : Fin 5 → ℝ, ∀ i, Metric.diam (powerCellW W p i) < 1
```
- **delta_pow** = lean4's P7Red.P7Pow_of_dirGoodP with S2 (r ≥ r₀ ⇒ Σs ≤ D) replaced by `hs`; data P7Chk.coverP_3795 (DirGoodP (1/4) (205/277)).
  No sphere, weights or r are used after S2 (E(s) ≻ 0 follows from s ∈ Δ(205/277), S4).
- **expow_dr**: if Σs ≤ 205/277, W = D/4 and delta_pow.  Else Σs ≥ D″ := 813717991675/2^40 (≤ 205/277: 205·2^40 − 277·813717991675 = 105).
  Relabel by a permutation sorting w ascending (all hypotheses permutation invariant; powerCellW (W ∘ σ) (p ∘ σ) i = powerCellW W p (σ i)).
  s_01 ∈ [0, 231/256] (|p 0 − p 1| ≥ 5/16 from EtaOK with μ = e_1 and w 0 ≤ 1/5), so s_01 lies in a slice j of DR5Q (decimal endpoints).
  **Cover** (§4, DR5COVER) ⇒ y ∈ Q_j (BOUNDS box, 65 facets, Σs row).  **Trees** (§3, DR5TREE) ⇒ with W = W_j(y) (rule of slice j)
  every powerCellW W p i has diam < 1.
- Relations used by the cover (all proved; METHOD.md §2): (V1) Σ_{b≠a} w_b s_ab + 2r + w_a = 1 [from Σ_b w_b q_ab = 2r];
  (V2) Σw = 1, sorted, w_a ≤ 1 − 2r ≤ 1/4; (V5) s_ab ≤ 1 − 1/(256 min(w_a, w_b)²) [EtaOK with μ = e_b]; (V6) PSD: for v ∈ ℝ⁵,
  r(Σv)² − Σ_{a<b} v_a v_b q_ab = |Σ v_a (p_a − o)|² ≥ 0; (V7) η: for μ ∈ Δ (μ_m = 0), Σ_b μ_b q_mb − Σ_{a<b} μ_aμ_b q_ab = |p_m − Σμ_b p_b|²
  ≥ 1/(256 w_m²); McCormick for z_ab = w_b s_ab.

## 3. DR5TREE — one file per (slice j, cell i): 75 files (format version 2)
```
DR5TREE 2
SLICE j CELL i
T t11 t12 ... t44            T row-major, integers / 2^24 (det ≠ 0)
YBOX lo0 hi0 ... lo10 hi10   claimed y-box, integers / 2^30
NPSD n
P v0 v1 v2 v3 v4             n lines, integers / 2^20; PSD row: -Σ_k v_a v_b s_k - (Σv)² r ≤ -Σ_k v_a v_b   (k = (a, b) ∈ PR)
MS 60                        dual multipliers are integers / 2^60 (≥ 0)
YCERT                        22 certificates: for k = 0..10: [max y_k ≤ YBOX hi_k], then [max -y_k ≤ -YBOX lo_k], over the rows ∩ BOUNDS
cert × 22                    cert := U cnt (row u) × cnt
FACET ax tree                4 times, ax = 0, 1, 2, 3 (sign −1; SYM 1)
tree := N tree × 8 | L corner × 8
corner := M n1 n2 n3 n4 h1 h2 h3 h4 t0  n1 n2 n3 n4 h1 h2 h3 h4 t0    (ν, θ, θ₀₀ for +x, then for −x; integers / 2^24)
          R r0 r1 K                                                   (r0, r1 integers / 2^20; K ≥ 1 = number of pieces)
          piece × K
piece := U cnt (row u) × cnt   (bound certificate)  |  Z cnt (row u) × cnt   (emptiness, phase 1)
END
```
**Rows** (inequalities R y ≤ H over y ∈ ℝ¹¹): 0..64 facets DIR_c · s ≤ BETA_c/2^24 (DR5Q), 65: −Σ_{k<10} s_k ≤ −DNUM/2^40, 66..65+n PSD rows,
66+n: piece upper row nk·y ≤ ρ_{k+1}² − n0, 67+n: piece lower row −nk·y ≤ n0 − ρ_k² (pieces only).
**Bound certificate** for max (c0 + c·y) over {rows, y ∈ box}: e = c − Σ u_i R_i; value c0 + Σ u_i H_i + Σ_k max(e_k lo_k, e_k hi_k).
**Phase 1** (Z): variables (y, t), rows R_i y − t ≤ H_i, y ∈ box, t ∈ [0, 1]; objective −t: e_y = −Σ u_i R_i, e_t = −1 + Σ u_i;
value Σ u_i H_i + Σ_k max(e_k lo_k, e_k hi_k) + max(0, e_t) < 0 ⇒ the set is empty.
**YCERT**: box = BOUNDS (DR5Q); rows 0..65+n; value ≤ YBOX hi_k (resp. ≤ −YBOX lo_k).  Hence Q_j := {rows 0..65+n} ∩ BOUNDS ⊆ YBOX.
**Tree walk**: facet root centre v0 = −e_ax, half-width h = 1, free coordinates f_0 < f_1 < f_2 (≠ ax).  N: children a = 0..7, centre
v0 + Σ_q (bit q of a ? +h/2 : −h/2) e_{f_q}, half-width h/2.  L: corner c = 0..7: u_c = v0 + Σ_q (bit q of c ? +h : −h) e_{f_q},
x = T u_c, d0 = T v0.
**Cell frame** (cell i): perm p = (i, then the other four ascending); relabelled defects s′_{k′} = s_{σ(k′)}, σ(k′) = index of (p a′, p b′)
for PR[k′] = (a′, b′); q′ = 1 − s′; E(y)_jj = q′_{0,j+1}, E(y)_jl = (q′_{0,j+1} + q′_{0,l+1} − q′_{j+1,l+1})/2; ε = diag E;
rule (DR5Q RULE BH BL GL KAP K0, /4096): W_a = BH·D_a (a = 2,3,4), W_a = BL·(D_0 + D_1)/2 + GL·D_a + KAP·s_01 + K0 (a = 0,1);
c_j(y) = (W_{p(j+1)} − W_{p(0)})/2.  All affine in y.
**G** (LEAN_CERT S6 = lean4 GbP): w = x + ν − 2θ, T′ = Σθ + θ₀₀ > 0, ν, θ, θ₀₀ ≥ 0:
G(x; m)(y) = wᵀE(y)w/(4T′) + ⟨w, ε(y)⟩/2 − ⟨ν, c(y)⟩ + T′  (affine in y).
**Corner check**: n(y) = d0ᵀE(y)d0 = n0 + nk·y, δ(y) = d0ᵀE(y)(x − d0) = δ0 + δk·y; on YBOX (exact interval sums) n ∈ [nlo, nhi],
δ ∈ [δlo, δhi]; require nlo > 0, 0 < r0 ≤ r1, r0² ≤ nlo, r1² ≥ nhi; ρ_k = r0 + (r1 − r0)k/K (k = 0..K), dmax = max(|δlo|, |δhi|).  Piece k
(ra = ρ_k, rb = ρ_{k+1}, ι = 2/(ra + rb), cc = dmax·max(|1/ra − ι|, |1/rb − ι|)):
l(y) = ra + (n(y) − ra²)/(ra + rb) + ι δ(y) − cc;  claim: max over {rows 0..67+n, y ∈ YBOX} of G(x; m⁺)(y) + G(−x; m⁻)(y) − l(y) < 0
(U: bound value < 0; Z: phase-1 value < 0).
**Soundness**: Lemma L (secant of √ on [ra², rb²]; |δ/√n − ιδ| ≤ cc) gives l(y) ≤ ⟨d0, x⟩_E/|d0|_E on the piece; pieces cover [nlo, nhi];
then LEAN_CERT S9 (rule M: multilinear corner weights, joint convexity of G in (x, m), right side linear in x), S10 (facets, SYM 1),
S11 (‖x − y‖² = λ(⟨x′, a_x⟩ + ⟨−x′, a_y⟩) < λ‖x′‖_E, Cauchy–Schwarz) ⇒ diam powerCellW W_j(y) p i < 1, for every real configuration
with y ∈ Q_j (PSD rows hold for real configurations, V6).

## 4. DR5COVER — one file per slice j: 15 files
```
DR5COVER 1
SLICE j
LMIN 183 2000  LMAX 1 4  RLO 3 8  RHI 759 2000  H2 1 256  SMAX 23 25  GRID 128  MS 60
box × (all tuples, in order)
END
box := B k0 k1 k2 k3 block
block := T                               trivially empty (some lb > ub after the initial bounds; the verifier recomputes this)
       | S sub × 16                      split (λ_0..λ_3 halved); sub := X | block   (X: no sorted λ, or λ_4 interval empty)
       | item item ...                   items in file order; the block ENDS at: Z cert1 (empty, phase 1) | a V step leaving
                                         lb_k > ub_k (empty) | Q cert (inside), which must follow exactly 65 F items
item := step | F cert                    F: next facet c (in order 0..64): max DIR_c·s ≤ BETA_c/2^24
      | Q cert                           max r ≤ BOUNDS hi_10 (= ρ_j)
      | Z cert1
step := C P v0 .. v4                     add PSD cut (integers / 2^20)
      | C H m u0 u1 u2 u3                add η cut for contact m, T = others ascending, μ_i = u_i/2^20, Σu = 2^20, u ≥ 0
      | V k g val cert                   bound update, g = +1: max v_k ≤ val/2^30 ⇒ ub_k := val/2^30; g = −1: max −v_k ≤ −val/2^30 ⇒ lb_k := val/2^30
cert  := U cnt (row u) × cnt  E cq (eq μ) × cq          (u ≥ 0, μ signed; integers / 2^60)
cert1 := U cnt (row u) × cnt  E cq (eq u⁺) × cq  N cq′ (eq u⁻) × cq′   (all ≥ 0)
```
**Tuples**: k0 ≤ k1 ≤ k2 ≤ k3 in [⌊128·LMIN⌋, ⌈128·LMAX⌉] (band A: 11..32), lexicographic; λ_a ∈ [max(k_a/128, LMIN), min((k_a+1)/128, LMAX)]
(a ≤ 3), λ_4 ∈ [max(1 − Σhi, lo_3, LMIN), min(1 − Σlo, LMAX)]; tuples with an empty interval are skipped (no line).  Every sorted λ
(Σ = 1, LMIN ≤ λ ≤ LMAX) lies in the box of k_a = min(⌊128 λ_a⌋, 32).  **Split** sub = mask 0..15: λ_a half (bit a of mask: upper half),
λ_4 re-derived with the parent's λ_4 bounds; X iff some lo_a > hi_{a+1} (a < 3) or λ_4 interval empty; X is checked by the verifier.
**Variables** v ∈ ℝ³⁶: s_0..s_9 (0..9), r (10), λ_0..λ_4 (11..15), z_ab = λ_b s_ab at 16 + 4a + j (j = position of b among the others).
**Initial bounds**: s ∈ [0, SMAX], s_01 ∈ [T0, T1] ∩ [0, SMAX], s_ab ≤ max(0, 1 − H2/min(hi_a, hi_b)²), r ∈ [RLO, RHI], λ in the box;
z_ab ∈ [min, max] of the four products of the current bounds of s_ab and λ_b (recomputed after every V step).
**Inequality rows** (current state): 0..79 McCormick, index 4·(4a + j) + t for (a, b) as in z, t = 0..3, with k = (a, b), L = λ_b,
[σ, τ] = bounds of s_k, [l, u] = bounds of λ_b: t0: l s_k + σ λ_b − z ≤ lσ;  t1: u s_k + τ λ_b − z ≤ uτ;  t2: −u s_k − σ λ_b + z ≤ −uσ;
t3: −l s_k − τ λ_b + z ≤ −lτ.  80: −Σ_{k<10} s_k ≤ −DNUM/2^40.  81..84: λ_a − λ_{a+1} ≤ 0.  85 + i: cut i (order of C steps).
PSD cut row as in §3 (r = v_10).  η cut (m, μ): row Σ_i μ_i s_{(m,T_i)} − Σ_{i<l} μ_iμ_l s_{(T_i,T_l)} ≤ Σμ_i − Σ_{i<l} μ_iμ_l − H2/ub(λ_m)²
with ub(λ_m) at the time of the C step (stays valid: bounds only shrink).  **Equality rows**: 0..4: Σ_{b≠a} z_ab + 2r + λ_a = 1; 5: Σλ = 1.
**Certificates**: cert value = Σ u_i H_i + Σ μ_j Hq_j + Σ_k max(e_k lo_k, e_k hi_k), e = c − Σ u_i R_i − Σ μ_j Rq_j, over the current box
of all 36 variables.  cert1 (phase 1, t ∈ [0, 10]): rows R_i v − t ≤ H_i, Rq_j v − t ≤ Hq_j (u⁺), −Rq_j v − t ≤ −Hq_j (u⁻); value
Σu_iH_i + Σu⁺_jHq_j − Σu⁻_jHq_j + Σ_k max(e_k lo_k, e_k hi_k) + max(0, 10·e_t) < 0, e = −Σu_iR_i − Σu⁺_jRq_j + Σu⁻_jRq_j, e_t = −1 + Σ all u.
V: value ≤ val/2^30 (g = +1) or ≤ −val/2^30 (g = −1); new bound replaces the old one (verifier: new interval ⊆ old, else T-like empty).
**Soundness**: every row holds for every real configuration of the box (§2 relations, McCormick from the bounds, cuts V6/V7, Σs ≥ D″
by case hypothesis), so the cover gives y ∈ Q_j or a contradiction.  Q_j also needs y ∈ BOUNDS: s_01 ∈ [T0, T1] ⊆ BOUNDS (DR5Q BOUNDS
are dyadic outer bounds of the decimal slice), s_k ∈ [0, 23/25] ⊆ BOUNDS, r ∈ [3/8, ρ_j].

## 5. DR5Q — one file: data shared by trees and cover
```
DR5Q 1
DNUM 813717991675 40         Σs ≥ DNUM/2^40 (D″)
NDIR 65
DIR c0 ... c9                65 lines, small integers (facet directions over s)
NSLICE 15
SLICE j T0n T0d T1n T1d      decimal slice [T0, T1] as rationals
BETA b0 ... b64              integers / 2^24
BOUNDS lo0 hi0 ... lo10 hi10 integers / 2^30 (box of y; lo10 = 3/8, hi10 = ρ_j)
RULE BH BL GL KAP K0         integers / 4096
END
```

## 6. Files, generators, status (Borsuk/agents/dr5/)
- Generators (Python, exact Fractions; HiGHS only proposes multipliers, rounded to integers / 2^MS, MS = 40 in all files, and re-verified):
  export_dr5q.py → DR5Q.txt (committed); export_tree.py → aws/cert/DR5TREE_<j>_c<i>.txt; export_cover.py → aws/cert/DR5COVER_<j>.part<I0>.txt
  (box chunks; concatenating the parts of slice j in I0 order gives DR5COVER_<j>.txt).  **ref_check.py** (reads only DR5Q + these files,
  exact rationals, no LP solver, independent of the generators) is the executable specification of §3–§5: if this text and ref_check.py
  differ, ref_check.py wins.  aws/cert/*.txt are gitignored (regenerate: mk_qE.py → remote queue); *.ok files hold ref_check's OK lines.
- **Full certificate (band A, D″), 2026-12-02 19:08 UTC: ALL VERIFIED** (CERT_SUMMARY.md): aws/cert/DR5TREE_<j>_c<i>.txt (75 files, 56,615 leaves, )
  and aws/cert/DR5COVER_<j>.txt (15 files, ; assembled from the chunks and pruned by prune_cover.py: cuts that no certificate
  references are dropped and the cut rows renumbered, ≈ 1% of the cuts remain); every file passes ref_check.py with DR5Q.txt;
  worst exact piece bound −1.33e-7.  These files are on this machine (gitignored); regenerate with mk_qE.py + cert_final.py.
- **Samples for the Lean pilot (committed):** cert_sample/DR5TREE_14_c0.txt and cert_sample/DR5COVER_14.txt (slice 14 = [0.78, 0.92]; both
  pass ref_check.py with DR5Q.txt).
- Measured (slice j = 14 = [0.78, 0.92]): DR5TREE 2 cell 0: 697 leaves, 5,576 corners, K = 1 for 5,485 corners (2: 67, 3: 12, 6: 12),
  5,727 piece certificates (5,713 U, 14 Z), , ref_check 31 s (Python); DR5COVER: 1,911 boxes (8 inside, 1,903 empty), , 6 s.
  (Format 1 with 6 pieces everywhere: 33,456 certificates, .)  All 75 trees: ≈ 55,000 leaves.
- Status of the data (D″ variant): trees aws/treesD2 + aws/tchkD2, cover aws/ccD (+ re-checks); see [local file] / CERT_SUMMARY.
- Expected size: ~55,000 leaves × 8 corners × (18 + 2 + 6 pieces × ≤ 12 duals) numbers; measured per tree by the exporter ([local file]).

## 7. M5 chain (cases (a), (b)) — what lean7 proves (paper: R5_reduction.md, LEAN_CERT.md §6; all reviewed)
- **T4h′(D, [h₀, h₁])** (certified by crux's t4vert.c, binary64 interval arithmetic): four affinely independent points p_a of K
  (a ∈ T) on S(o, √r), n unit normal of H = aff T with max_K ⟨x − o, n⟩ ≤ ½, h = ⟨p_a − o, n⟩ ∈ [h₀, h₁], s_T ≥ 0, Σ s_T ≤ D ⇒
  the cap {⟨x − o, n⟩ ≤ C(h)} and the four Voronoi cylinders over H (above C(h)) have diam < 1.  **One instance suffices for both
  cases: D = 529/8192, [−9/128, 3/32]** (pieces and C(h) in LEAN_CERT §6 table: 4 pieces on [−9/128, −41/1024], the 5 pieces of
  instance (a) on [−41/1024, 1/16] — D = 1311/16384 ≥ 529/8192 —, 4 pieces on [1/16, 3/32]).  lean6's T4Chk covers h = 0 (T4Cell);
  T4h′ needs h ≠ 0 (o off H): new checker instances or an exact re-encoding of the t4vert data (lean7's choice).
- **Frame**: choose ±n with max_K ⟨x − o, n⟩ ≤ ½ (width ≤ diam K = 1).
- **Lemma S4** (crux T4_note (e)): μ ∈ Δ_T with Σ_{a<b} μ_aμ_b q_ab ≥ ρ > 1/3 ⇒ Σ s_T ≤ (3 − 8ρ)/(4ρ − 1);
  ρ₀ = 25105/67652 gives exactly 529/8192.
- **Case (a)** (w_m ≤ 183/2000, any such m): R0(c) Σ_{a<b ∈ T} w_a w_b q_ab = r(1 − 2w_m), so μ = w_T/(1 − w_m) has value
  r(1 − 2w_m)/(1 − w_m)² ≥ (3/8)(1634/2000)/(1817/2000)² = 0.371196… ≥ ρ₀; R1: h = −w_m z_m/(1 − w_m), z_m = ⟨p_m − o, n⟩ ∈ [−√r, ½] ⇒
  h ∈ [−0.0504, 0.0621] ⊂ [−9/128, 3/32].  (R4, R5 and T4h with o′ ∈ conv are NOT needed.)
- **Case (b)** (witness m, μ): P1 |h| = dist(o, H_m) ≤ w_m dist(p_m, Σμ_b p_b) = η ≤ 9/128; P2 with ν = μ: μ′ = w_T + w_m μ gives
  Σ μ′_aμ′_b q_ab = r − η² ≥ ρ₀.
- **Regime** for T4h′ parts and for powerCellW: parts cover K, each part ∩ K inside the certified body (lean6 T4Rule_of_T4Cell, P7Rule_of_P7Pow).

## 8. Band B (optional, below 3/8): r_B = 3256431/8695552 ≤ r ≤ 3/8 (COVERAGE_B.md) — certificates being exported
Same formats; data file DR5Q_B.txt (slice polytopes from aggB2, rules_B.json, D″, r-bounds [r_B, ρ_j]); trees aws/certB/DR5TREE_<j>_c<i>.txt,
covers aws/certB/DR5COVER_<j>.txt (header LMIN 2/27, LMAX 1 − 2r_B = 1091345/4347776, RLO r_B, RHI 3/8, H2 1/256; standard enumeration).
Lean chain: (a) λ_min ≤ 2/27 ⇒ Lemma R′ ⇒ T4h′(1311/16384, [−41/1024, 1/16]); (b) some η ≤ 1/16 ⇒ Lemma P (b) ⇒ T4h′(1199/16384,
[−1/16, 17/256]); (c) otherwise Lemma Δ or these certificates (λ ≥ 2/27, EtaOK, r_B ≤ r ≤ 3/8).  Target: `P7Rule r_B` restricted to
five contacts, i.e. Open5 (3/8) shrinks to 3/10 ≤ R² < r_B.

## Changes
- 2026-12-02 20:07 UTC (dr5): §8 band B (data and chain; certificates in progress).
- 2026-12-02 19:08 UTC (dr5, no format change): full band-A D″ certificate exported and verified (§6); covers pruned (prune_cover.py).
- 2026-12-02 17:30 UTC **v3 (dr5): DR5TREE format version 2** — the number of pieces K is per corner ("R r0 r1 K", K pieces follow; the
  NPIECE header line is gone).  K = 1 suffices for 98% of the corners of the sample, so the file is 3.2x smaller and has 5.8x fewer piece
  certificates.  ref_check.py reads versions 1 and 2; all exported files are version 2.  DR5Q and DR5COVER unchanged.
- 2026-12-02 17:08 UTC (dr5, no format change): sample files cert_sample/ for lean7's pilot (§6).
- 2026-12-02 17:07 UTC v2.2 (dr5): DR5TREE corner check also requires 0 < r0 ≤ r1 (reviewer 17:07 UTC, point D: a negative r1 could pass r1² ≥ nhi; the
  generator always writes r1 = ⌈√nhi·2^20⌉/2^20 > 0).  ref_check.py updated.  Review of COVERAGE.md and §7 (case (a) via T4h′, witness μ in (b)) and of
  the slice-boundary fix: OK (METHOD.md §6).
- 2026-12-02 16:59 UTC v2.1 (dr5): DR5COVER block grammar stated precisely (items in file order, C/V steps may occur between F items, end conditions);
  MS = 40 in all files; file names and measured sizes (§6); ref_check.py is the executable specification.  No change to DR5Q/DR5TREE.
- 2026-12-02 16:37 UTC v2 (dr5): supersedes v1.  D_cover = D″ = 813717991675/2^40 ≤ 205/277 (composes with coverP_3795); r ∈ [3/8, 759/2000] closed;
  EtaOK non-strict; slice bounds of Q_j are dyadic outer bounds of the decimal slices (v1 used binary64 values of the decimals, which left
  ~1e-17 gaps at slice boundaries between cover and trees — fixed in the D″ certificates); certificate formats DR5Q/DR5TREE/DR5COVER;
  M5 chain needs only T4h′(529/8192, [−9/128, 3/32]).
