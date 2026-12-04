# Review package R3 (lean58: Theorem B for n = 8 in Lean), 2026-12-04T14:38:14.088Z
## Source: simplex8 proof.md (paper; reviewed), n = 8 part of Theorem A and §3
Theorem A (n = 8): for λ, μ ∈ P (barycentric cell of v0 inside all unit balls): |λ − μ|² ≤ 2, equality iff {λ, μ} = {λ_S, λ_T}, λ_S = (1/3)1_S − (1/6)1_{S^c}, |S| = |T| = 5, S ∩ T = {0}. Lemma Φ(8): Φ8 < 0 on D8×D8 except at p* = (1/4,1/4,1/4,1/4) where Φ8 = 0 (outside the box B* by branch and bound; inside by a local LP certificate Φ8 ≤ −8r + 160r² ≤ −3r).
**n = 8.**  Points x_S (S a 5-subset of Z_9 = {0..8}, λ = λ_S): x_S ∈ C_j ⇔ j ∈ S.  By Theorem A the unit pairs inside
C_j ∩ Omega are exactly {x_S, x_T} with S ∩ T = {j}; for fixed S ∋ j the partner is unique: T_j(S) := {j} ∪ S^c.

*Tie-break rule.*  f(S) := min{ j ∈ S : j+1 (mod 9) ∉ S } (a cyclic run-end of S; exists since ∅ ≠ S ≠ Z_9).
If S ∩ T = {j} and f(S) = j, then j+1 ∉ S, so j+1 ∈ T (S ∪ T = Z_9), so j is not a run-end of T: f(T) ≠ j.

*Lemma B (sharpness).*  There is κ > 0 such that for every 5-set S, j ∈ S, T = T_j(S) and z ∈ C_j ∩ Omega:
|z - x_S|^2 <= 1 - κ |z - x_T|.
*Proof.*  By symmetry take j = 0, S = {0..4}, T = {0,5,6,7,8}.  At x_T the active constraints of C_0 ∩ Omega are the
spheres |x - v_m| <= 1 (m = 1..4; normal ∝ λ_T - e_m) and the cells λ_m <= λ_0 (m = 5..8; normal ∝ e_m - e_0); the ball
B(c, R_8) and all other constraints are inactive (|λ_T|^2 = 2/3 < 1).  `cert_sharp8.py` (exact): the 8 normals are linearly
independent and λ_T - λ_S = Σ (3/10)(λ_T - e_m) + Σ (1/10)(e_m - e_0), all coefficients > 0.  For z ∈ C_0 ∩ Omega, u := z - x_T
satisfies <ν_k, u> <= 0 for all 8 normals (sphere: |z - v_m|^2 <= 1 = |x_T - v_m|^2 gives 2<x_T - v_m, u> <= -|u|^2).
With M the (invertible) normal matrix: <x_T - x_S, u> = Σ γ_k <ν_k, u> <= -γ_min |Mu|_1 <= -c|u|, c := γ_min/||M^{-1}|| > 0.
So |z - x_S|^2 = 1 + 2<x_T - x_S, u> + |u|^2 <= 1 - c|u| for |u| <= c.  For |u| >= c: the compact set
{z ∈ C_0 ∩ Omega : |z - x_T| >= c} contains no unit partner of x_S (Theorem A), so |z - x_S|^2 <= 1 - ε there, ε > 0, and
|z - x_T| <= 1.  Take κ := min(c, ε).  ∎

*Parts.*  Let 𝒮 := {S : x_S ∈ K}.  Choose 0 < r < min( (1 - sqrt3/2)/2,  κ/2,  min{1 - sqrt(1 - κ dist(x_T, K)) :
S ∈ 𝒮, T = T_{f(S)}(S) ∉ 𝒮} ) (dist(x_T, K) > 0 for x_T ∉ K since K is closed; an empty minimum is +∞).  Define
A_j := (K ∩ C_j) \ ⋃{ B°(x_S, r) : S ∈ 𝒮, j ∈ S, f(S) ≠ j },   F_j := A_j ∪ ⋃{ K ∩ B̄(x_S, r) : S ∈ 𝒮, f(S) = j }.
F_j is closed.  Cover: z ∈ K lies in some C_j; if z ∉ A_j it lies in B°(x_S, r) with f(S) ≠ j, hence in F_{f(S)}.
No unit pair in F_j (then diam F_j < 1, as F_j is compact and diam K = 1).  Let y, z ∈ F_j, |y - z| = 1.
(i) y, z ∈ A_j: by Theorem A {y, z} = {x_S, x_T}, S ∩ T = {j}, S, T ∈ 𝒮; by the rule f(S) ≠ j or f(T) ≠ j, say f(S) ≠ j;
then x_S ∈ B°(x_S, r) was removed from A_j: contradiction.
(ii) y ∈ B̄(x_S, r), z ∈ B̄(x_{S'}, r), f(S) = f(S') = j: S = S' gives |y - z| <= 2r < 1; otherwise j ∈ S ∩ S' ≠ {j}
(rule), so |S ∩ S'| >= 2 and |x_S - x_{S'}|^2 = (5 - |S ∩ S'|)/4 <= 3/4, |y - z| <= sqrt3/2 + 2r < 1.
(iii) y ∈ K ∩ B̄(x_S, r) with f(S) = j, z ∈ A_j; T := T_j(S); Lemma B: |z - x_S|^2 <= 1 - κ|z - x_T|.
 - T ∈ 𝒮: f(T) ≠ j, so B°(x_T, r) was removed: |z - x_T| >= r.  Identity (d = x_S - x_T, |d| = 1, u = y - x_S,
   v = z - x_T): |y - z|^2 = 1 + (|y - x_T|^2 - 1) + (|z - x_S|^2 - 1) - 2<u, v>.  Here |y - x_T| <= 1 (both in K), so
   |y - z|^2 <= 1 - κ|v| + 2r|v| < 1 (r < κ/2, |v| >= r > 0).
 - T ∉ 𝒮: |z - x_T| >= dist(x_T, K), so |y - z| <= r + sqrt(1 - κ dist(x_T, K)) < 1 by the choice of r.
(iv) the symmetric case.  ∎

## 4. Corollary C (completion criterion)  [reviewer 2026-12-02: no gaps, with §1 remark and Corollary D]

## Lean (proofs omitted; all compile with Lean v4.35.0-rc2 + Mathlib; no sorry)
Shared definitions (LNThmA):
/-- A(t) = (n + 2 - 2t - n t²)/(n + 1). -/
noncomputable def A (n : ℕ) (t : ℝ) : ℝ := ((n : ℝ) + 2 - 2 * t - n * t ^ 2) / ((n : ℝ) + 1)

/-- The domain D_n of the reduction (proof.md Steps 2 and 4), with the W-bounds. -/
structure Dom (n : ℕ) (t δ W : ℝ) : Prop where
  t0 : 0 ≤ t
  t1 : t ≤ 1
  dlo : 1 - t ≤ ((n : ℝ) + 1) * δ
  dA : 2 * δ ≤ A n t
  W0 : 0 ≤ W
  W1 : 4 * W ^ 2 ≤ n * (A n t - 2 * δ)
  WI : W = 0 ∨ ∃ k : ℕ, 1 ≤ k ∧ k < n ∧ W ≤ k * t ∧ W ≤ ((n : ℝ) - k) * δ

/-- Φ_n of proof.md Step 5, with W, W' as variables. -/
noncomputable def Phi (n : ℕ) (t δ W t' δ' W' : ℝ) : ℝ :=
  2 * ((n : ℝ) + 1) * (min (t' * W) (δ * W') + min (t * W') (δ' * W)) + 2 - 2 * n * t * t' - 2 * (t + t')
    - 2 * ((n : ℝ) + 1) * (δ + δ')

/-- The cell P in barycentric coordinates. -/
structure InP (n : ℕ) (l : Fin (n + 1) → ℝ) : Prop where
  sum1 : ∑ i, l i = 1
  max0 : ∀ j, l j ≤ l 0
  ball : ∀ j, ∑ i, l i ^ 2 ≤ 1 + 2 * l j

RegSplit (LNRows): def RegSplit (n : ℕ) : Prop := ∀ K : Set (E n), IsCompact K → Metric.diam K = 1 → (∃ v : Fin (n + 1) → E n, (∀ i, v i ∈ K) ∧ ∀ i j, i ≠ j → dist (v i) (v j) = 1) → Splits n K, where Splits n K := ∃ A : Fin (n + 1) → Set (E n), K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1.
### LNB8Phi.lean (Lemma Φ(8))
def inLoc (b : Box) : Bool :=
  decide ((7 : ℚ) / 32 ≤ b.t0) && decide (b.t1 ≤ (9 : ℚ) / 32) && decide ((7 : ℚ) / 32 ≤ b.d0) &&
    decide (b.d1 ≤ (9 : ℚ) / 32) && decide ((7 : ℚ) / 32 ≤ b.s0) && decide (b.s1 ≤ (9 : ℚ) / 32) &&
    decide ((7 : ℚ) / 32 ≤ b.e0) && decide (b.e1 ≤ (9 : ℚ) / 32)

/-- The local box B* in (t, δ, t', δ'). -/
def InLocP (t δ t' δ' : ℝ) : Prop :=
  7/32 ≤ t ∧ t ≤ 9/32 ∧ 7/32 ≤ δ ∧ δ ≤ 9/32 ∧ 7/32 ≤ t' ∧ t' ≤ 9/32 ∧ 7/32 ≤ δ' ∧ δ' ≤ 9/32

/-- Branch and bound, boxes inside B* skipped. -/
def bbo (n : ℕ) (η : ℚ) : ℕ → Box → Bool
  | 0, b => inLoc b || boxOK n η b
  | k + 1, b => inLoc b || boxOK n η b || (bbo n η k b.split.1 && bbo n η k b.split.2)

theorem inLoc_sound {b : Box} (h : inLoc b = true) {t δ t' δ' : ℝ} (hm : b.Mem t δ t' δ') :
    InLocP t δ t' δ' := by ...

/-- The certificate run for n = 8 (native_decide). -/
theorem bbo8 : bbo 8 (1 / 1000) 40 root = true := by ...

/-- **Lemma Φ(8), outside B*.** -/
theorem phi8_out {t δ W t' δ' W' : ℝ} (hD : Dom 8 t δ W) (hD' : Dom 8 t' δ' W') (hloc : ¬ InLocP t δ t' δ') :
    Phi 8 t δ W t' δ' W' ≤ -((1 / 1000 : ℚ) : ℝ) := ...

/-- W-bounds near p*: the tangent plane L₁ of √(2(A - 2δ)) and the count bounds 4t, 4δ. -/
theorem W_local {t δ W : ℝ} (hD : Dom 8 t δ W) (h1 : 7/32 ≤ t) (h2 : t ≤ 9/32) (h3 : 7/32 ≤ δ) (h4 : δ ≤ 9/32) :
    W ≤ 1 - 2/3 * (t - 1/4) - 2 * (δ - 1/4) ∧ W ≤ 4 * t ∧ W ≤ 4 * δ := by ...

/-- **Lemma Φ(8), inside B*.** With r = |d|_∞ attained on some face: Φ₈ ≤ -3r. -/
theorem phi8_local {t δ W t' δ' W' r : ℝ} (hD : Dom 8 t δ W) (hD' : Dom 8 t' δ' W')
    (hr0 : 0 ≤ r) (hr : r ≤ 1/32)
    (ha : |t - 1/4| ≤ r) (hb : |δ - 1/4| ≤ r) (ha' : |t' - 1/4| ≤ r) (hb' : |δ' - 1/4| ≤ r)
    (hface : |t - 1/4| = r ∨ |δ - 1/4| = r ∨ |t' - 1/4| = r ∨ |δ' - 1/4| = r) :
    Phi 8 t δ W t' δ' W' ≤ -3 * r := by ...

/-- **Lemma Φ(8)**: Φ₈ ≤ 0 on Dom × Dom. -/
theorem phi8_nonpos {t δ W t' δ' W' : ℝ} (hD : Dom 8 t δ W) (hD' : Dom 8 t' δ' W') :
    Phi 8 t δ W t' δ' W' ≤ 0 := by ...

/-- **Lemma Φ(8), equality**: Φ₈ ≥ 0 only at p* = (1/4, 1/4, 1/4, 1/4). -/
theorem phi8_star {t δ W t' δ' W' : ℝ} (hD : Dom 8 t δ W) (hD' : Dom 8 t' δ' W')
    (h0 : 0 ≤ Phi 8 t δ W t' δ' W') : t = 1/4 ∧ δ = 1/4 ∧ t' = 1/4 ∧ δ' = 1/4 := by ...

### LNB8A.lean
/-- The critical pair (λ_S, λ_T) with S ∩ T = {0}. -/
def IsCritPair (l m : Fin 9 → ℝ) : Prop :=
  l 0 = 1/3 ∧ m 0 = 1/3 ∧
    ∀ k : Fin 8, (l k.succ = 1/3 ∧ m k.succ = -1/6) ∨ (l k.succ = -1/6 ∧ m k.succ = 1/3)

/-- **Theorem A(8)** (algebraic): |λ - μ|² ≤ 2 on P × P, with equality only for critical pairs. -/
theorem thmA8 {l m : Fin 9 → ℝ} (hl : InP 8 l) (hm : InP 8 m) :
    ∑ i, (l i - m i) ^ 2 ≤ 2 ∧ (∑ i, (l i - m i) ^ 2 = 2 → IsCritPair l m) := by ...

### LNBary.lean (generic n)
/-- The point with barycentric coordinates λ. -/
def pt (v : Fin (n + 1) → E n) (l : Fin (n + 1) → ℝ) : E n := ∑ i, l i • v i

/-- Nearest-vertex cell of v_j inside all unit balls B(v_i, 1). -/
def InCell (v : Fin (n + 1) → E n) (j : Fin (n + 1)) (x : E n) : Prop :=
  (∀ i, dist x (v i) ≤ 1) ∧ ∀ i, dist x (v j) ≤ dist x (v i)

theorem dist_pt (l m : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (hm : ∑ i, m i = 1) :
    2 * dist (pt v l) (pt v m) ^ 2 = ∑ i, (l i - m i) ^ 2 := by ...

theorem exists_pt (hn : 0 < n) (x : E n) : ∃ l : Fin (n + 1) → ℝ, ∑ i, l i = 1 ∧ pt v l = x := by ...

theorem pt_inj (l m : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (hm : ∑ i, m i = 1) (h : pt v l = pt v m) :
    l = m := by ...

/-- The cell conditions in barycentric coordinates. -/
theorem cell_coords (l : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (j : Fin (n + 1)) (h : InCell v j (pt v l)) :
    (∀ i, l i ≤ l j) ∧ ∀ i, ∑ k, l k ^ 2 ≤ 1 + 2 * l i := by ...

/-- Relabelling: the cell of v_j in coordinates λ is the cell of v₀ in coordinates λ ∘ swap 0 j. -/
theorem inP_swap (l : Fin (n + 1) → ℝ) (hl : ∑ i, l i = 1) (j : Fin (n + 1)) (hmax : ∀ i, l i ≤ l j)
    (hball : ∀ i, ∑ k, l k ^ 2 ≤ 1 + 2 * l i) : ThmA.InP n (fun i => l (Equiv.swap 0 j i)) := by ...

### LNB8G1.lean
/-- crit S: 1/3 on S, -1/6 off S. -/
noncomputable def crit (S : Finset (Fin 9)) (i : Fin 9) : ℝ := if i ∈ S then 1/3 else -1/6

/-- The critical point X S. -/
noncomputable def X (S : Finset (Fin 9)) : E 8 := Bary.pt v (crit S)

theorem X_mem_cell {S : Finset (Fin 9)} (hS : S.card = 5) {j : Fin 9} (hj : j ∈ S) : Bary.InCell v j (X v S) := by ...

theorem X_inj {S S' : Finset (Fin 9)} (hS : S.card = 5) (hS' : S'.card = 5) (h : X v S = X v S') : S = S' := by ...

theorem dist_X {S S' : Finset (Fin 9)} (hS : S.card = 5) (hS' : S'.card = 5) :
    2 * dist (X v S) (X v S') ^ 2 = (10 - 2 * ((S ∩ S').card : ℝ)) / 4 := by ...

/-- **Theorem A(8), geometric form.** -/
theorem thmA8_geo (j : Fin 9) (y z : E 8) (hy : Bary.InCell v j y) (hz : Bary.InCell v j z) :
    dist y z ≤ 1 ∧ (dist y z = 1 → ∃ S T : Finset (Fin 9), S.card = 5 ∧ T.card = 5 ∧ S ∩ T = {j} ∧
      y = X v S ∧ z = X v T) := by ...

### LNB8G2.lean (Lemma B; local part is a new elementary argument replacing the paper's normal-matrix inverse)
/-- The complementary critical set {j} ∪ Sᶜ. -/
def tcomp (j : Fin 9) (S : Finset (Fin 9)) : Finset (Fin 9) := insert j (Finset.univ \ S)

/-- **Local inequality in barycentric coordinates.** -/
theorem local_coords {S : Finset (Fin 9)} {j : Fin 9} (hS : S.card = 5) (hj : j ∈ S) (l : Fin 9 → ℝ)
    (hl1 : ∑ i, l i = 1) (hmax : ∀ i, l i ≤ l j) (hball : ∀ i, ∑ k, l k ^ 2 ≤ 1 + 2 * l i) :
    ∑ i, (l i - crit S i) ^ 2 ≤
      2 - (∑ i, |l i - crit (tcomp j S) i|) / 22 + (∑ i, |l i - crit (tcomp j S) i|) ^ 2 := by ...

/-- **Lemma B, local part.** -/
theorem lemmaB_local {S : Finset (Fin 9)} {j : Fin 9} (hS : S.card = 5) (hj : j ∈ S) (z : E 8)
    (hz : Bary.InCell v j z) (hsmall : dist z (X v (tcomp j S)) ≤ 1/200) :
    dist z (X v S) ^ 2 ≤ 1 - dist z (X v (tcomp j S)) / 88 := by ...

/-- **Lemma B, far part** (compactness + equality case of Theorem A(8)). -/
theorem lemmaB_far {S : Finset (Fin 9)} {j : Fin 9} (hS : S.card = 5) (hj : j ∈ S) :
    ∃ ε > 0, ∀ z, Bary.InCell v j z → 1/200 ≤ dist z (X v (tcomp j S)) → dist z (X v S) ≤ 1 - ε := by ...

/-- **Lemma B.** -/
theorem lemmaB {S : Finset (Fin 9)} {j : Fin 9} (hS : S.card = 5) (hj : j ∈ S) :
    ∃ κ > 0, ∀ z, Bary.InCell v j z → dist z (X v S) ^ 2 ≤ 1 - κ * dist z (X v (tcomp j S)) := by ...

/-- **Lemma B, uniform constant** over all (S, j). -/
theorem lemmaB_unif : ∃ κ > 0, ∀ (S : Finset (Fin 9)) (j : Fin 9), S.card = 5 → j ∈ S → ∀ z, Bary.InCell v j z →
    dist z (X v S) ^ 2 ≤ 1 - κ * dist z (X v (tcomp j S)) := by ...

### LNB8G3.lean (run-end rule, partition)
/-- A cyclic run-end of S (an element j ∈ S with j + 1 ∉ S, indices mod 9), if any. -/
noncomputable def runEnd (S : Finset (Fin 9)) : Fin 9 :=
  if h : ∃ j ∈ S, j + 1 ∉ S then Classical.choose h else 0

theorem runEnd_spec {S : Finset (Fin 9)} (hS : S.card = 5) : runEnd S ∈ S ∧ runEnd S + 1 ∉ S := by ...

/-- **The rule.** -/
theorem rule {S T : Finset (Fin 9)} (hS : S.card = 5) (hT : T.card = 5) {j : Fin 9} (hST : S ∩ T = {j})
    (hf : runEnd S = j) : runEnd T ≠ j := by ...

theorem two_le_inter {S S' : Finset (Fin 9)} (hS : S.card = 5) (hS' : S'.card = 5) (hne : S ≠ S')
    (hf : runEnd S' = runEnd S) : 2 ≤ (S ∩ S').card := by ...

theorem four_point (y z a b : E 8) :
    dist y z ^ 2 = dist y b ^ 2 + dist z a ^ 2 - dist a b ^ 2 - 2 * ⟪y - a, z - b⟫_ℝ := by ...

theorem diam_lt_one_of_compact {F : Set (E 8)} (hF : IsCompact F) (h : ∀ y ∈ F, ∀ z ∈ F, dist y z < 1) :
    Metric.diam F < 1 := by ...

/-- **Theorem B, n = 8.** -/
theorem reg8 : RegSplit 8 := by ...

/-- **n = 8 with Theorem B.** Borsuk(8) ⟺ rows m = 3..8 on [5/18, (m-1)/(2m)] and the top row m = 9 on [5/18, 4/9). -/
theorem borsuk8_iff_rowsB : BorsukN 8 ↔
    RowOn 8 3 (Set.Icc (5/18) (1/3)) ∧ RowOn 8 4 (Set.Icc (5/18) (3/8)) ∧ RowOn 8 5 (Set.Icc (5/18) (2/5)) ∧
    RowOn 8 6 (Set.Icc (5/18) (5/12)) ∧ RowOn 8 7 (Set.Icc (5/18) (3/7)) ∧ RowOn 8 8 (Set.Icc (5/18) (7/16)) ∧
    RowOn 8 9 (Set.Ico (5/18) (4/9)) := by ...

## #print axioms
LNB8Phi.lean (errors: 0)
  Borsuk58.ThmA.phi8_local: [propext, Classical.choice, Quot.sound]
  Borsuk58.ThmA.phi8_nonpos: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bbo8._native.native_decide.ax_1_1]
  Borsuk58.ThmA.phi8_star: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bbo8._native.native_decide.ax_1_1]
LNB8A.lean (errors: 0)
  Borsuk58.ThmA.thmA8: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bbo8._native.native_decide.ax_1_1]
LNBary.lean (errors: 0)
  Borsuk58.Bary.dist_pt: [propext, Classical.choice, Quot.sound]
  Borsuk58.Bary.exists_pt: [propext, Classical.choice, Quot.sound]
  Borsuk58.Bary.pt_inj: [propext, Classical.choice, Quot.sound]
  Borsuk58.Bary.cell_coords: [propext, Classical.choice, Quot.sound]
  Borsuk58.Bary.inP_swap: [propext, Classical.choice, Quot.sound]
LNB8G1.lean (errors: 0)
  Borsuk58.B8.thmA8_geo: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bbo8._native.native_decide.ax_1_1]
  Borsuk58.B8.dist_X: [propext, Classical.choice, Quot.sound]
  Borsuk58.B8.X_mem_cell: [propext, Classical.choice, Quot.sound]
LNB8G2.lean (errors: 0)
  Borsuk58.B8.local_coords: [propext, Classical.choice, Quot.sound]
  Borsuk58.B8.lemmaB_unif: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bbo8._native.native_decide.ax_1_1]
LNB8G3.lean (errors: 0)
  Borsuk58.B8.reg8: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bbo8._native.native_decide.ax_1_1]
  Borsuk58.borsuk8_iff_rowsB: [propext, Classical.choice, Quot.sound, Borsuk58.ThmA.bbo8._native.native_decide.ax_1_1]

